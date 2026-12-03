#!/usr/bin/env python3
"""Stage 4: filter Orientia-versus-DEG BLASTP hits.

Keeps hits with identity >= 30 %, query coverage >= 70 % and E-value <= 1e-5.

Usage:  python scripts/essentiality/04_filter_deg_hits.py [--input FILE] [--output FILE]
Output: results/essentiality/recreated/DEG_BLASTP_filtered.tsv (headerless TSV)
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import orientia_utils as u  # noqa: E402

def filter_hits(path: Path) -> tuple[int, list[list[str]]]:
    """Return (number of input hits, rows passing all thresholds)."""
    total, kept = 0, []
    for fields in u.read_blast(path):
        total += 1
        u.orthogroup_of(fields[0])
        if u.passes_thresholds(float(fields[2]), float(fields[6]), float(fields[7])):
            kept.append(fields)
    return total, kept


def main() -> None:
    """Command-line entry point."""
    parser = u.make_parser(__doc__)
    parser.add_argument("--input", type=Path, help="raw tabular BLASTP against DEG")
    parser.add_argument("--output", type=Path, help="filtered output file")
    args = parser.parse_args()
    source = args.input or args.root / "data/raw/blast/DEG_BLASTP_all_hits.tsv"
    target = args.output or args.root / "results/essentiality/recreated/DEG_BLASTP_filtered.tsv"
    total, kept = filter_hits(source)
    if not kept:
        raise u.PipelineError("No DEG hit passed the thresholds")
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("".join("\t".join(r) + "\n" for r in kept), encoding="utf-8")
    u.log.info("Kept %d of %d DEG hits; wrote %s", len(kept), total, target)


if __name__ == "__main__":
    u.run_cli(main)
