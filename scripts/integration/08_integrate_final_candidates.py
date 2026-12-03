#!/usr/bin/env python3
"""Stages 9 and 10: integrate DEG and human-homology evidence.

Final candidates are orthogroups that (1) have DEG hits in all 20 proteomes and
(2) have no protein with a strong human hit. The list is a filtered set sorted
by orthogroup ID; it is not a ranking.

Usage:  python scripts/integration/08_integrate_final_candidates.py
Output: results/final_candidates/recreated/
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import orientia_utils as u  # noqa: E402

COLUMNS = ["Orthogroup", "Strains_With_DEG_Hit", "Protein_Hits", "Average_Identity",
           "Average_Coverage", "Best_DEG_ID", "Best_Gene_Name", "Best_Function",
           "Best_Organism", "Proteins_With_Human_Hits", "Strong_Homology_Proteins",
           "Human_Homology_Flag", "Best_Human_Protein", "Best_Human_Description",
           "Best_Human_Percent_Identity", "Best_Human_Query_Coverage", "Best_Human_Evalue",
           "Flag_Reviewed_SwissProt_Hits_Only"]
RENAMED = {"Human_Homology_Flag": "Orthogroup_Flag",
           "Best_Human_Percent_Identity": "Best_Percent_Identity",
           "Best_Human_Query_Coverage": "Best_Query_Coverage",
           "Best_Human_Evalue": "Best_Evalue"}


def by_orthogroup(rows: list[dict], name: str) -> dict[str, dict]:
    """Index rows by orthogroup, rejecting duplicates."""
    index = {r["Orthogroup"]: r for r in rows}
    if len(index) != len(rows):
        raise u.PipelineError(f"Duplicate orthogroup rows in {name}")
    return index


def integrate(candidates: list[str], essential: dict, human: dict, sens: dict):
    """Return (final rows, excluded rows). Missing evidence is an error."""
    final, excluded = [], []
    for og in sorted(candidates):
        if og not in essential or og not in human or og not in sens:
            raise u.PipelineError(f"{og}: essentiality or human-homology evidence is missing")
        h = human[og]
        flag = h["Orthogroup_Flag"]
        if flag == "FLAGGED":
            excluded.append({"Orthogroup": og, "Reason": "Strong human homology detected",
                             "Strong_Homology_Proteins": h["Strong_Homology_Proteins"],
                             "Best_Human_Protein": h["Best_Human_Protein"]})
            continue
        if flag != "NO_STRONG_HIT":
            raise u.PipelineError(f"{og}: unknown human homology flag '{flag}'")
        merged = {**essential[og], **h}
        merged["Flag_Reviewed_SwissProt_Hits_Only"] = sens[og]["Flag_Reviewed_SwissProt_Hits_Only"]
        final.append({c: merged[RENAMED.get(c, c)] for c in COLUMNS})
    return final, excluded


def main() -> None:
    """Command-line entry point."""
    root = u.make_parser(__doc__).parse_args().root
    ess_dir = root / "results/essentiality/recreated"
    hum_dir = root / "results/human_homology/recreated"
    out = root / "results/final_candidates/recreated"
    genes = u.read_tsv(ess_dir / "DEG_Candidate_Genes.tsv", ["Orthogroup"])
    essential = by_orthogroup(u.read_tsv(ess_dir / "DEG_Orthogroup_Essentiality_Summary.tsv",
                                         ["Orthogroup", *COLUMNS[1:9]]), "essentiality summary")
    human = by_orthogroup(u.read_tsv(hum_dir / "Human_Homology_Orthogroup_Summary.tsv",
                                     ["Orthogroup", "Orthogroup_Flag"]), "human summary")
    sens = by_orthogroup(u.read_tsv(hum_dir / "Human_Screen_Sensitivity.tsv",
                                    ["Orthogroup", COLUMNS[-1]]), "sensitivity table")
    final, excluded = integrate([g["Orthogroup"] for g in genes], essential, human, sens)
    if not final:
        raise u.PipelineError("No candidate passed both criteria")
    chosen = {r["Orthogroup"] for r in final}
    records = [r for r in u.read_fasta(ess_dir / "DEG_Candidate_Proteins.faa")
               if u.orthogroup_of(r.header) in chosen]
    expected = sum(int(r["Protein_Hits"]) for r in final)
    if len(records) != expected:
        raise u.PipelineError(f"Final FASTA has {len(records)} proteins; table implies {expected}")
    u.write_tsv(out / "Final_Prioritized_Drug_Target_Candidates.tsv", COLUMNS, final)
    u.write_tsv(out / "Excluded_Human_Homology_Flagged.tsv",
                ["Orthogroup", "Reason", "Strong_Homology_Proteins", "Best_Human_Protein"], excluded)
    u.write_fasta(out / "Final_Prioritized_Candidate_Proteins.faa", records)
    u.log.info("Final candidates: %d orthogroups (%d proteins); excluded: %d",
               len(final), len(records), len(excluded))


if __name__ == "__main__":
    u.run_cli(main)
