#!/usr/bin/env python3
"""Stage 5: annotate filtered DEG hits and select the best hit per query.

The original DEG annotation file was not supplied. Annotation per DEG_ID is
therefore recovered from the historical annotated table and saved to
data/processed/DEG_annotation_lookup.tsv.

Tie-break rules among hits of one query:
  documented (default): bit score, E-value, identity, coverage, DEG_ID
                        (the rule in the earlier 05_select_best_deg_hit.py)
  historical:           bit score, then lowest DEG_ID (inferred; it reproduces
                        the historical best-hit table)

Usage:  python scripts/essentiality/05_select_best_deg_hit.py [--tie-break historical]
Output: results/essentiality/recreated/
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import orientia_utils as u  # noqa: E402

ANNOTATION = ["DEG_ID", "DEG_Length", "Gene_Name", "COG", "Class", "Function", "Organism"]


def annotation_lookup(path: Path) -> dict[str, dict]:
    """Build {DEG_ID: annotation}, rejecting contradictory entries."""
    lookup: dict[str, dict] = {}
    for row in u.read_tsv(path, ANNOTATION):
        entry = {k: row[k] for k in ANNOTATION}
        if lookup.setdefault(row["DEG_ID"], entry) != entry:
            raise u.PipelineError(f"Conflicting annotation for {row['DEG_ID']}")
    return lookup


def annotate(filtered: Path, lookup: dict[str, dict]) -> list[dict]:
    """Attach annotation columns to each filtered BLAST row."""
    rows = []
    for fields in u.read_blast(filtered):
        info = lookup.get(fields[1])
        if info is None:
            raise u.PipelineError(f"No annotation available for DEG identifier {fields[1]}")
        if info["DEG_Length"] != fields[5]:
            raise u.PipelineError(f"{fields[1]}: BLAST subject length differs from annotation")
        row = dict(zip(u.ANNOTATED_COLUMNS[:9], fields))
        row.update({k: info[k] for k in ANNOTATION[2:]})
        rows.append(row)
    return rows


def ranking(row: dict, rule: str = "documented") -> tuple:
    """Sort key; the smallest key is the best hit."""
    if rule == "historical":
        return (-float(row["Bit_Score"]), row["DEG_ID"])
    if rule != "documented":
        raise u.PipelineError(f"Unknown tie-break rule: {rule}")
    return (-float(row["Bit_Score"]), float(row["Evalue"]), -float(row["Identity"]),
            -float(row["Query_Coverage"]), row["DEG_ID"])


def best_per_query(rows: list[dict], rule: str = "documented") -> list[dict]:
    """Return one best hit per query, in order of first appearance."""
    best: dict[str, dict] = {}
    for row in rows:
        query = row["Orientia_Protein"]
        if query not in best or ranking(row, rule) < ranking(best[query], rule):
            best[query] = row
    return list(best.values())


def main() -> None:
    """Command-line entry point."""
    parser = u.make_parser(__doc__)
    parser.add_argument("--tie-break", choices=["documented", "historical"], default="documented")
    args = parser.parse_args()
    root = args.root
    out = root / "results/essentiality/recreated"
    lookup = annotation_lookup(root / "results/essentiality/historical/DEG_BLASTP_annotated.tsv")
    u.write_tsv(root / "data/processed/DEG_annotation_lookup.tsv", ANNOTATION,
                [lookup[k] for k in sorted(lookup)])
    rows = annotate(out / "DEG_BLASTP_filtered.tsv", lookup)
    u.write_tsv(out / "DEG_BLASTP_annotated.tsv", u.ANNOTATED_COLUMNS, rows)
    best = best_per_query(rows, args.tie_break)
    u.write_tsv(out / "DEG_BLASTP_best_per_query.tsv", u.ANNOTATED_COLUMNS, best)
    u.log.info("Best hits for %d queries (tie-break: %s)", len(best), args.tie_break)


if __name__ == "__main__":
    u.run_cli(main)
