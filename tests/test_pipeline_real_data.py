"""Integration tests on the supplied research data, run in temporary copies."""
import orientia_utils as u
from conftest import ROOT, load_script

compare = load_script("quality_control/10_compare_with_historical.py")
verify = load_script("quality_control/verify_original_files.py")
human = load_script("human_homology/07_screen_human_homology.py")

FINAL = "results/final_candidates/recreated/Final_Prioritized_Drug_Target_Candidates.tsv"


def table(root, path, key="Orthogroup"):
    return {r[key]: r for r in u.read_tsv(root / path)}


def ids(path):
    return {line.split("\t")[0] for line in path.read_text().split("\n")
            if line.startswith("OG")}


def test_original_files_unchanged():
    total, problems = verify.verify(ROOT)
    assert total == 65 and problems == []


def test_orthology_counts(documented_run):
    summary = table(documented_run, "results/orthology/recreated/Orthology_Summary.tsv", "Category")
    got = [int(r["Orthogroups"]) for r in summary.values()]
    assert got == [4393, 505, 346, 140, 87]


def test_stage_counts(documented_run):
    base = documented_run / "results"
    assert len(list(u.read_blast(base / "essentiality/recreated/DEG_BLASTP_filtered.tsv"))) == 13800
    assert len(u.read_tsv(base / "essentiality/recreated/DEG_BLASTP_best_per_query.tsv")) == 1165
    assert len(u.read_fasta(base / "essentiality/recreated/DEG_Candidate_Proteins.faa")) == 1060
    final = table(documented_run, FINAL)
    excluded = table(documented_run,
                     "results/final_candidates/recreated/Excluded_Human_Homology_Flagged.tsv")
    assert (len(final), len(excluded)) == (31, 22) and not set(final) & set(excluded)


def test_final_outputs_are_consistent(documented_run):
    base = documented_run / "results/final_candidates"
    final = set(table(documented_run, FINAL))
    records = u.read_fasta(base / "recreated/Final_Prioritized_Candidate_Proteins.faa")
    assert len(records) == 620 and {u.orthogroup_of(r.header) for r in records} == final
    assert final == ids(base / "historical/Step4_2_NonHumanHomology_31_OGs.txt")
    source = {}
    for path in u.proteome_files(documented_run / "data/raw/proteomes"):
        source.update({r.token: r.sequence for r in u.read_fasta(path)})
    assert all(source[u.accession_of(r.header)] == r.sequence for r in records)


def test_kato_proteins_are_screened(documented_run):
    rows = u.read_tsv(documented_run /
                      "results/human_homology/recreated/Human_Homology_Protein_Summary.tsv")
    kato = [r for r in rows if r["Query_ID"].endswith("|Kato")]
    assert len(kato) == 53 and any(int(r["Human_Hit_Count"]) for r in kato)


def test_32_vs_31_difference_is_explained(documented_run):
    base = documented_run / "results"
    old32 = ids(base / "final_candidates/historical/Step4_32_No_Human_Hit_OGs.txt")
    sens = table(documented_run, "results/human_homology/recreated/Human_Screen_Sensitivity.tsv")
    for column in ("Flag_Best_Hit_Only", "Flag_Reviewed_SwissProt_Hits_Only"):
        assert {o for o, r in sens.items() if r[column] == "NO_STRONG_HIT"} == old32
    assert old32 - set(table(documented_run, FINAL)) == {"OG0000453"}


def test_previous_recreation_reproduced(documented_run):
    report = u.read_tsv(documented_run / "results/comparison/Comparison_Report.tsv")
    earlier = [r for r in report if r["Reference_Set"] == "previous_recreation"
               and "Final_Prioritized_Drug" not in r["Reference_File"]]
    assert len(earlier) == 7 and all(r["Status"] == "MATCH" for r in earlier)


def test_historical_rule_reproduces_deg_results(historical_run):
    base = historical_run / "results/essentiality"
    for name, key in (("DEG_BLASTP_best_per_query.tsv", ["Orientia_Protein"]),
                      ("DEG_Orthogroup_Essentiality_Summary.tsv", ["Orthogroup"])):
        old = compare.load(base / "historical" / name, "table", key)
        new = compare.load(base / "recreated" / name, "table", key)
        assert compare.compare(old, new) == ([], [], [])


def test_historical_human_differences_come_only_from_kato_ids(historical_run):
    """Dropping Kato hits, as the historical script did, restores its tables."""
    queries = u.index_by_token(u.read_fasta(
        historical_run / "results/essentiality/recreated/DEG_Candidate_Proteins.faa"))
    hits = human.load_hits(historical_run / "data/raw/blast/Orientia_vs_Human_BLASTP.tsv", queries)
    hits = {q: h for q, h in hits.items() if not q.endswith("|Kato")}
    proteins = human.protein_summary(queries, hits, "historical")
    groups = human.orthogroup_summary(proteins, "historical")
    base = historical_run / "results/human_homology/historical"
    new = {queries[r["Query_ID"]].header: {k: str(v) for k, v in r.items() if k != "Query_ID"}
           for r in proteins}
    old = compare.load(base / "Human_Homology_Protein_Summary.tsv", "table", ["Query_ID"])
    for row in old.values():
        row.pop("Query_ID")
    assert compare.compare(old, new) == ([], [], [])
    new = {r["Orthogroup"]: {k: str(v) for k, v in r.items()} for r in groups}
    old = compare.load(base / "Human_Homology_Orthogroup_Summary.tsv", "table", ["Orthogroup"])
    assert compare.compare(old, new) == ([], [], [])


def test_tie_break_does_not_change_candidates(documented_run, historical_run):
    assert set(table(documented_run, FINAL)) == set(table(historical_run, FINAL))


def test_reruns_are_byte_identical(documented_run):
    import subprocess, sys
    path = documented_run / FINAL
    before = path.read_bytes()
    subprocess.run([sys.executable, str(ROOT / "scripts/integration/08_integrate_final_candidates.py"),
                    "--root", str(documented_run)], check=True, capture_output=True)
    assert path.read_bytes() == before
