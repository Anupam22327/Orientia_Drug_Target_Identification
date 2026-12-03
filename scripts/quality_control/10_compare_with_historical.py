#!/usr/bin/env python3
"""Compare recreated outputs with historical and earlier-recreation files.

Tables are matched on key columns; shared columns are compared numerically where
possible. FASTA files are compared by header and sequence. Differences are
reported, never corrected.

Usage:  python scripts/quality_control/10_compare_with_historical.py
Output: results/comparison/Comparison_Report.tsv and Comparison_Differences.tsv
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import orientia_utils as u  # noqa: E402

REPORT = ["Reference_Set", "Reference_File", "Recreated_File", "Reference_Records",
          "Recreated_Records", "Only_In_Reference", "Only_In_Recreated",
          "Differing_Cells", "Columns_That_Differ", "Status"]
DIFFS = ["Reference_Set", "Reference_File", "Key", "Column", "Reference_Value", "Recreated_Value"]

OG = ["Orthogroup"]
HIT = ["Orientia_Protein", "DEG_ID"]
E, H, F, O = "essentiality", "human_homology", "final_candidates", "orthology"
# (stage, reference file, recreated file, kind, key columns)
PAIRS = [
    (O, "Single_Copy_Core_Orthogroup_Master.tsv", None, "table", ["Orthogroup_ID"]),
    (O, "Single_Copy_Core_Proteins_87_OGs.faa", None, "fasta", None),
    (E, "DEG_BLASTP_filtered.tsv", None, "lines", None),
    (E, "DEG_BLASTP_annotated.tsv", None, "table", HIT),
    (E, "DEG_BLASTP_best_per_query.tsv", None, "table", ["Orientia_Protein"]),
    (E, "DEG_Orthogroup_Essentiality_Summary.tsv", None, "table", OG),
    (E, "DEG_53_Candidate_Genes.tsv", "DEG_Candidate_Genes.tsv", "table", OG),
    (E, "DEG_53_Candidate_Proteins.faa", "DEG_Candidate_Proteins.faa", "fasta", None),
    (H, "Human_Homology_Protein_Summary.tsv", None, "table", ["Query_ID"]),
    (H, "Human_Homology_Orthogroup_Summary.tsv", None, "table", OG),
    (H, "Human_No_Qualifying_Hit_Orthogroups.tsv", None, "table", OG),
    (F, "Step4_candidate_OGs.txt", "../../essentiality/recreated/DEG_Candidate_Genes.tsv", "ids", None),
    (F, "Step4_32_No_Human_Hit_OGs.txt",
     "../../human_homology/recreated/Human_No_Qualifying_Hit_Orthogroups.tsv", "ids", None),
    (F, "Step4_2_NonHumanHomology_31_OGs.txt", "Final_Prioritized_Drug_Target_Candidates.tsv", "ids", None),
    (F, "Step4_2_NonHumanHomology_31_OGs.faa", "Final_Prioritized_Candidate_Proteins.faa", "fasta", None),
    (F, "Step4_32_No_Human_Hit_Proteins.faa", "Final_Prioritized_Candidate_Proteins.faa", "fasta", None),
    (F, "Final_Prioritized_Drug_Target_Candidates.tsv", None, "table", OG),
    (F, "Final_Prioritized_Candidate_Proteins.faa", None, "fasta", None),
]


def same(a: str, b: str) -> bool:
    """Equal as text, or as numbers within rounding tolerance."""
    if a == b:
        return True
    try:
        x, y = float(a), float(b)
    except ValueError:
        return False
    # Absolute tolerance covers 4-decimal averages; zero keeps tiny E-values exact.
    tolerance = 1.01e-4 if min(abs(x), abs(y)) >= 1 else 0.0
    return math.isclose(x, y, rel_tol=1e-9, abs_tol=tolerance)


def load(path: Path, kind: str, keys) -> dict:
    """Load a file as {key: {column: value}}."""
    if kind == "fasta":
        return {r.header: {"Sequence": r.sequence} for r in u.read_fasta(path)}
    if kind == "lines":
        return {"\t".join(f[:2]): dict(zip(u.BLAST_COLUMNS, f)) for f in u.read_blast(path)}
    if kind == "ids":
        words = u.require_file(path).read_text(encoding="utf-8").splitlines()
        ids = [w.split("\t")[0].strip() for w in words]
        return {i: {} for i in ids if i and i != "Orthogroup"}
    rows = u.read_tsv(path, keys)
    table = {"|".join(r[k] for k in keys): r for r in rows}
    if len(table) != len(rows):
        raise u.PipelineError(f"{path.name}: key columns are not unique")
    return table


def compare(reference: dict, recreated: dict):
    """Return (only in reference, only in recreated, differing cells)."""
    cells = [(key, column, value, recreated[key][column])
             for key, row in reference.items() if key in recreated
             for column, value in row.items()
             if column in recreated[key] and not same(value, recreated[key][column])]
    return sorted(set(reference) - set(recreated)), sorted(set(recreated) - set(reference)), cells


def main() -> None:
    """Command-line entry point."""
    root = u.make_parser(__doc__).parse_args().root
    report, details = [], []
    for reference_set in ("historical", "previous_recreation"):
        for stage, name, new_name, kind, keys in PAIRS:
            reference_name = name
            if reference_set == "previous_recreation":
                if not name.startswith("Final_"):
                    stem, suffix = name.rsplit(".", 1)
                    reference_name = f"{stem}_recreated.{suffix}"
            base = root / "results" / stage
            reference = base / reference_set / reference_name
            if not reference.is_file():
                continue
            recreated = base / "recreated" / (new_name or name)
            old, new = load(reference, kind, keys), load(recreated, kind, keys)
            lost, gained, cells = compare(old, new)
            status = "MATCH" if not (lost or gained or cells) else "DIFFERS"
            report.append({
                "Reference_Set": reference_set,
                "Reference_File": reference.relative_to(root).as_posix(),
                "Recreated_File": recreated.resolve().relative_to(root.resolve()).as_posix(),
                "Reference_Records": len(old), "Recreated_Records": len(new),
                "Only_In_Reference": len(lost), "Only_In_Recreated": len(gained),
                "Differing_Cells": len(cells),
                "Columns_That_Differ": "; ".join(sorted({c[1] for c in cells})), "Status": status})
            for key, column, a, b in cells:
                if column != "Sequence":
                    details.append(dict(zip(DIFFS, [reference_set, reference_name, key, column, a, b])))
            for keys_list, label in ((lost, "ONLY_IN_REFERENCE"), (gained, "ONLY_IN_RECREATED")):
                details.extend(dict(zip(DIFFS, [reference_set, reference_name, k, label, "", ""]))
                               for k in keys_list)
            u.log.info("%-7s %s / %s", status, reference_set, reference_name)
    if not report:
        raise u.PipelineError("No reference files found to compare")
    u.write_tsv(root / "results/comparison/Comparison_Report.tsv", REPORT, report)
    u.write_tsv(root / "results/comparison/Comparison_Differences.tsv", DIFFS, details)


if __name__ == "__main__":
    u.run_cli(main)
