"""Unit tests using small synthetic inputs (not research data)."""
import subprocess
import sys

import orientia_utils as u
import pytest
from conftest import ROOT, load_script

filt = load_script("essentiality/04_filter_deg_hits.py")
best = load_script("essentiality/05_select_best_deg_hit.py")
summ = load_script("essentiality/06_summarize_essentiality.py")
human = load_script("human_homology/07_screen_human_homology.py")
integ = load_script("integration/08_integrate_final_candidates.py")
orth = load_script("orthology/02_summarize_orthofinder.py")
blast = load_script("blast/run_blastp.py")


def write(path, text):
    path.write_text(text, encoding="utf-8")
    return path


def blast_line(query="OG1|a.faa|P1", subject="D1", identity=40, coverage=80, evalue=1e-20, bits=100):
    return f"{query}\t{subject}\t{identity}\t100\t120\t130\t{coverage}\t{evalue}\t{bits}"


# --- input files and FASTA parsing -----------------------------------------
def test_missing_and_empty_files_are_reported(tmp_path):
    with pytest.raises(u.PipelineError, match="not found"):
        u.require_file(tmp_path / "absent.tsv")
    with pytest.raises(u.PipelineError, match="empty"):
        u.require_file(write(tmp_path / "e.tsv", ""))


def test_fasta_multiline_and_crlf(tmp_path):
    records = u.read_fasta(write(tmp_path / "a.faa", ">A one [X]\r\nMK\r\nLV\r\n\r\n>B\nMM*\n"))
    assert [(r.token, r.sequence) for r in records] == [("A", "MKLV"), ("B", "MM*")]


@pytest.mark.parametrize("text", ["MKV\n", ">\nMKV\n", ">A\n", ">A\nMK1V\n",
                                  ">A\nMK\n>A\nMK\n"])
def test_malformed_fasta_is_rejected(tmp_path, text):
    with pytest.raises(u.PipelineError):
        u.read_fasta(write(tmp_path / "bad.faa", text))


def test_missing_column_and_ragged_row(tmp_path):
    with pytest.raises(u.PipelineError, match="missing column"):
        u.read_tsv(write(tmp_path / "a.tsv", "A\n1\n"), ["B"])
    with pytest.raises(u.PipelineError, match="number of columns"):
        u.read_tsv(write(tmp_path / "b.tsv", "A\tB\n1\n"))


# --- identifiers ------------------------------------------------------------
def test_identifier_parts():
    header = "OG0000302|Kato PP|KJV56844.1"
    assert u.orthogroup_of(header) == "OG0000302"
    assert u.strain_of(header) == "Kato PP"
    assert u.accession_of(header) == "KJV56844.1"
    assert u.subject_accession("sp|P22557|HEM0_HUMAN") == "P22557"
    assert u.subject_accession("plain") == "plain"


@pytest.mark.parametrize("identifier", ["XAF1", "foo|bar", "OGx|a|b", ""])
def test_unexpected_identifier(identifier):
    with pytest.raises(u.PipelineError):
        u.orthogroup_of(identifier)


def test_space_truncated_identifier_resolves():
    record = u.FastaRecord("OG1|Kato PP|KJV1", "MK")
    assert u.index_by_token([record])["OG1|Kato"] is record
    with pytest.raises(u.PipelineError, match="truncate"):
        u.index_by_token([record, u.FastaRecord("OG1|Kato PP|KJV2", "MK")])


def test_organism_and_strain_labels():
    header = "X.1 protein [4Fe-4S] [Orientia tsutsugamushi str. Kato PP]"
    assert u.strain_label(header, "1protein.faa") == "Kato PP"
    assert u.strain_label("X.1 p [Orientia tsutsugamushi]", "9protein.faa") == "9protein.faa"


# --- BLAST filtering ----------------------------------------------------------
@pytest.mark.parametrize("identity,coverage,evalue,expected", [
    (30, 70, 1e-5, True), (29.999, 70, 1e-5, False),
    (30, 69, 1e-5, False), (30, 70, 1.1e-5, False)])
def test_threshold_boundaries(identity, coverage, evalue, expected):
    assert u.passes_thresholds(identity, coverage, evalue) is expected


def test_filter_hits(tmp_path):
    path = write(tmp_path / "h.tsv", blast_line() + "\n" + blast_line(identity=10) + "\n")
    total, kept = filt.filter_hits(path)
    assert total == 2 and len(kept) == 1


@pytest.mark.parametrize("line", ["a\tb", blast_line(identity="x"), blast_line(identity=140),
                                  blast_line(evalue="nan")])
def test_bad_blast_rows(tmp_path, line):
    with pytest.raises(u.PipelineError):
        filt.filter_hits(write(tmp_path / "h.tsv", line + "\n"))


# --- best hits and summaries --------------------------------------------------
def deg(query, deg_id, bits=100, evalue="1e-20", identity="40", coverage="80"):
    return {"Orientia_Protein": query, "DEG_ID": deg_id, "Bit_Score": str(bits), "Evalue": evalue,
            "Identity": identity, "Query_Coverage": coverage, "Gene_Name": "g",
            "Function": "f", "Organism": "o"}


def test_best_hit_rules():
    rows = [deg("OG1|a|P", "D1", evalue="2e-20"), deg("OG1|a|P", "D2"), deg("OG1|a|P", "D3", bits=90)]
    assert best.best_per_query(rows, "documented")[0]["DEG_ID"] == "D2"
    assert best.best_per_query(rows, "historical")[0]["DEG_ID"] == "D1"
    with pytest.raises(u.PipelineError):
        best.best_per_query(rows + rows, "other")


def test_orthogroup_summary_and_candidates():
    rows = [deg("OG1|a|P", "D1", identity="30"), deg("OG1|b|Q", "D2", bits=200, identity="50"),
            deg("OG2|a|R", "D1")]
    table = summ.summarize(rows)
    assert table[0]["Strains_With_DEG_Hit"] == 2
    assert table[0]["Average_Identity"] == 40 and table[0]["Best_DEG_ID"] == "D2"
    assert summ.select_candidates(table, 2) == ["OG1"]


def test_core_classification():
    result = orth.classify([1] * 18 + [0, 0])
    assert result["Core_90_percent"] and not result["Core_95_percent"]
    assert not result["Single_Copy_Core"]
    assert orth.classify([1] * 20)["Single_Copy_Core"]


# --- human homology and integration ------------------------------------------
def human_hit(query, identity, coverage=90, bits=100, subject="sp|P1|X_HUMAN"):
    return [query, subject, str(identity), "100", "120", "130", str(coverage), "1e-20",
            str(bits), "desc"]


def test_any_hit_flags_even_if_best_hit_fails():
    queries = u.index_by_token([u.FastaRecord("OG1|a|P", "M"), u.FastaRecord("OG2|a|Q", "M")])
    hits = {"OG1|a|P": [human_hit("OG1|a|P", 28, bits=200),
                        human_hit("OG1|a|P", 31, bits=100, subject="tr|T1|Y_HUMAN")]}
    proteins = human.protein_summary(queries, hits)
    groups = human.orthogroup_summary(proteins)
    assert [g["Orthogroup_Flag"] for g in groups] == ["FLAGGED", "NO_STRONG_HIT"]
    first = human.sensitivity(queries, hits)[0]
    assert first["Flag_Best_Hit_Only"] == "NO_STRONG_HIT"
    assert first["Flag_Reviewed_SwissProt_Hits_Only"] == "NO_STRONG_HIT"


def test_unknown_blast_query_is_rejected(tmp_path):
    path = write(tmp_path / "h.tsv", "\t".join(human_hit("OG9|a|Z", 40)) + "\n")
    with pytest.raises(u.PipelineError, match="not in the candidate FASTA"):
        human.load_hits(path, {})


def test_integration_excludes_flagged_and_requires_evidence():
    essential = {o: {"Orthogroup": o, **{c: "1" for c in integ.COLUMNS[1:9]}} for o in ("OG1", "OG2")}
    keys = ["Proteins_With_Human_Hits", "Strong_Homology_Proteins", "Best_Human_Protein",
            "Best_Human_Description", "Best_Percent_Identity", "Best_Query_Coverage", "Best_Evalue"]
    people = {o: {"Orthogroup": o, "Orthogroup_Flag": f, **{k: "" for k in keys}}
              for o, f in (("OG1", "NO_STRONG_HIT"), ("OG2", "FLAGGED"))}
    sens = {o: {integ.COLUMNS[-1]: "x"} for o in people}
    final, excluded = integ.integrate(["OG1", "OG2"], essential, people, sens)
    assert [r["Orthogroup"] for r in final] == ["OG1"]
    assert [r["Orthogroup"] for r in excluded] == ["OG2"]
    with pytest.raises(u.PipelineError, match="missing"):
        integ.integrate(["OG3"], essential, people, sens)


# --- command line -------------------------------------------------------------
def test_blast_command_construction(tmp_path):
    make, run = blast.commands(tmp_path / "q", tmp_path / "d", tmp_path / "p", tmp_path / "o",
                               "human", 1e-5, 2, 500)
    assert make[0] == "makeblastdb" and run[0] == "blastp" and run[-1].endswith("stitle")


@pytest.mark.parametrize("script", sorted(
    p.relative_to(ROOT).as_posix() for p in (ROOT / "scripts").rglob("*.py")
    if p.parent.name != "common"))
def test_every_script_has_help(script, tmp_path):
    done = subprocess.run([sys.executable, str(ROOT / script), "--help"], cwd=tmp_path,
                          capture_output=True, text=True)
    assert done.returncode == 0 and "usage" in done.stdout.lower()


def test_clear_error_for_wrong_root(tmp_path):
    done = subprocess.run([sys.executable, str(ROOT / "scripts/essentiality/04_filter_deg_hits.py"),
                           "--root", str(tmp_path)], capture_output=True, text=True)
    assert done.returncode == 1 and "Input file not found" in done.stderr
    assert "Traceback" not in done.stderr
