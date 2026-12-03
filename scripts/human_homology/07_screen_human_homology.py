#!/usr/bin/env python3
"""Stages 7 and 8: screen candidates against human proteins.

A protein is flagged when ANY of its human hits has identity >= 30 %, query
coverage >= 70 % and E-value <= 1e-5. An orthogroup is FLAGGED when any member
protein is flagged. BLAST identifiers truncated at a space (e.g. 'Kato PP') are
resolved to their full FASTA records.

Note: the supplied BLASTP table contains both reviewed (sp|) and unreviewed
(tr|) UniProt entries. A sensitivity table reports alternative rules; it does
not change the primary result.

Usage:  python scripts/human_homology/07_screen_human_homology.py [--tie-break historical]
Output: results/human_homology/recreated/
"""
from __future__ import annotations

from collections import defaultdict
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import orientia_utils as u  # noqa: E402

PROTEIN = ["Query_ID", "Orthogroup", "Human_Hit_Count", "Best_Human_Accession",
           "Best_Human_Description", "Best_Percent_Identity", "Best_Query_Coverage",
           "Best_Evalue", "Best_Bitscore", "Strong_Homology_Flag", "Protein_Accession",
           "Strong_Hit_Count"]
GROUP = ["Orthogroup", "Total_Orientia_Proteins", "Proteins_With_Human_Hits",
         "Strong_Homology_Proteins", "Best_Human_Protein", "Best_Human_Description",
         "Best_Percent_Identity", "Best_Query_Coverage", "Best_Evalue", "Best_Bitscore",
         "Orthogroup_Flag"]
SENSITIVITY = ["Orthogroup", "Flag_All_Hits_Primary", "Flag_Best_Hit_Only",
               "Flag_Reviewed_SwissProt_Hits_Only"]


def hit_key(hit: list[str], rule: str) -> tuple:
    """Sort key; smallest is best. 'historical' ranks by bit score only."""
    if rule == "historical":
        return (-float(hit[8]),)
    return (-float(hit[8]), float(hit[7]), -float(hit[2]), -float(hit[6]))


def is_strong(hit: list[str]) -> bool:
    """True when a BLAST row meets all human-homology thresholds."""
    return u.passes_thresholds(float(hit[2]), float(hit[6]), float(hit[7]))


def load_hits(path: Path, queries: dict) -> dict[str, list[list[str]]]:
    """Group human hits by query, rejecting queries absent from the FASTA."""
    hits: dict[str, list[list[str]]] = defaultdict(list)
    for fields in u.read_blast(path, with_title=True):
        if fields[0] not in queries:
            raise u.PipelineError(f"BLAST query '{fields[0]}' is not in the candidate FASTA")
        hits[fields[0]].append(fields)
    return hits


def protein_summary(queries: dict, hits: dict, rule: str = "documented") -> list[dict]:
    """One row per candidate protein."""
    rows = []
    for token, record in queries.items():
        found = hits.get(token, [])
        best = min(found, key=lambda h: hit_key(h, rule)) if found else None
        strong = sum(is_strong(h) for h in found)
        rows.append({
            "Query_ID": token, "Orthogroup": u.orthogroup_of(token),
            "Human_Hit_Count": len(found),
            "Best_Human_Accession": u.subject_accession(best[1]) if best else "",
            "Best_Human_Description": best[9] if best else "",
            "Best_Percent_Identity": best[2] if best else "",
            "Best_Query_Coverage": best[6] if best else "",
            "Best_Evalue": best[7] if best else "",
            "Best_Bitscore": best[8] if best else "",
            "Strong_Homology_Flag": "YES" if strong else "NO",
            "Protein_Accession": u.accession_of(record.header),
            "Strong_Hit_Count": strong})
    return rows


def orthogroup_summary(proteins: list[dict], rule: str = "documented") -> list[dict]:
    """Aggregate protein rows to orthogroups."""
    groups: dict[str, list[dict]] = defaultdict(list)
    for row in proteins:
        groups[row["Orthogroup"]].append(row)
    summary = []
    for og in sorted(groups):
        rows = groups[og]
        found = [r for r in rows if int(r["Human_Hit_Count"]) > 0]
        strong = sum(r["Strong_Homology_Flag"] == "YES" for r in rows)

        def key(row):
            score = -float(row["Best_Bitscore"])
            return (score,) if rule == "historical" else (score, float(row["Best_Evalue"]))

        best = min(found, key=key) if found else {}
        summary.append({
            "Orthogroup": og, "Total_Orientia_Proteins": len(rows),
            "Proteins_With_Human_Hits": len(found), "Strong_Homology_Proteins": strong,
            "Best_Human_Protein": best.get("Best_Human_Accession", ""),
            **{k: best.get(k, "") for k in GROUP[5:10]},
            "Orthogroup_Flag": "FLAGGED" if strong else "NO_STRONG_HIT"})
    return summary


def sensitivity(queries: dict, hits: dict) -> list[dict]:
    """Compare the primary any-hit rule with best-hit-only and sp|-only rules."""
    flags = {u.orthogroup_of(t): [False, False, False] for t in queries}
    for token, found in hits.items():
        state = flags[u.orthogroup_of(token)]
        state[0] |= any(map(is_strong, found))
        state[1] |= is_strong(min(found, key=lambda h: hit_key(h, "documented")))
        state[2] |= any(h[1].startswith("sp|") and is_strong(h) for h in found)
    label = {True: "FLAGGED", False: "NO_STRONG_HIT"}
    return [dict(zip(SENSITIVITY, [og, *(label[v] for v in flags[og])])) for og in sorted(flags)]


def main() -> None:
    """Command-line entry point."""
    parser = u.make_parser(__doc__)
    parser.add_argument("--tie-break", choices=["documented", "historical"], default="documented")
    args = parser.parse_args()
    root = args.root
    out = root / "results/human_homology/recreated"
    queries = u.index_by_token(
        u.read_fasta(root / "results/essentiality/recreated/DEG_Candidate_Proteins.faa"))
    hits = load_hits(root / "data/raw/blast/Orientia_vs_Human_BLASTP.tsv", queries)
    proteins = protein_summary(queries, hits, args.tie_break)
    groups = orthogroup_summary(proteins, args.tie_break)
    table = sensitivity(queries, hits)
    u.write_tsv(out / "Human_Homology_Protein_Summary.tsv", PROTEIN, proteins)
    u.write_tsv(out / "Human_Homology_Orthogroup_Summary.tsv", GROUP, groups)
    u.write_tsv(out / "Human_Homologous_Proteins.tsv", PROTEIN,
                [r for r in proteins if r["Strong_Homology_Flag"] == "YES"])
    u.write_tsv(out / "Human_No_Qualifying_Hit_Orthogroups.tsv", ["Orthogroup"],
                [{"Orthogroup": r["Orthogroup"]} for r in groups
                 if r["Orthogroup_Flag"] == "NO_STRONG_HIT"])
    u.write_tsv(out / "Human_Screen_Sensitivity.tsv", SENSITIVITY, table)
    for column in SENSITIVITY[1:]:
        u.log.info("%s: %d orthogroups without a strong hit", column,
                   sum(r[column] == "NO_STRONG_HIT" for r in table))


if __name__ == "__main__":
    u.run_cli(main)
