#!/usr/bin/env python3
"""Verify that every preserved original file is byte-identical (SHA-256).

Usage: python scripts/quality_control/verify_original_files.py
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import orientia_utils as u  # noqa: E402

def verify(root: Path) -> tuple[int, list[str]]:
    """Return (files checked, list of problems)."""
    rows = u.read_tsv(root / "data/metadata/original_file_manifest.tsv", ["Current_Path", "SHA256"])
    problems = []
    for row in rows:
        path = root / row["Current_Path"]
        if not path.is_file():
            problems.append(f"missing: {row['Current_Path']}")
        elif hashlib.sha256(path.read_bytes()).hexdigest() != row["SHA256"]:
            problems.append(f"modified: {row['Current_Path']}")
    return len(rows), problems


def main() -> None:
    """Command-line entry point."""
    root = u.make_parser(__doc__).parse_args().root
    total, problems = verify(root)
    if problems:
        raise u.PipelineError("Original files changed:\n  " + "\n  ".join(problems))
    u.log.info("All %d original files are present and unchanged", total)


if __name__ == "__main__":
    u.run_cli(main)
