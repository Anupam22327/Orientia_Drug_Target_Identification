#!/usr/bin/env python3
"""Run the complete analysis (stages 1-10, Excel export and comparison).

Starts from the supplied proteomes, OrthoFinder tables and BLASTP tables; it
does not re-run OrthoFinder or BLAST.

Usage:  python scripts/run_pipeline.py [--tie-break historical] [--skip-excel]
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPTS / "common"))
import orientia_utils as u  # noqa: E402

STAGES = [
    "quality_control/verify_original_files.py",
    "quality_control/01_validate_proteomes.py",
    "orthology/02_summarize_orthofinder.py",
    "orthology/03_build_single_copy_core.py",
    "essentiality/04_filter_deg_hits.py",
    "essentiality/05_select_best_deg_hit.py",
    "essentiality/06_summarize_essentiality.py",
    "human_homology/07_screen_human_homology.py",
    "integration/08_integrate_final_candidates.py",
    "integration/09_export_excel.py",
    "quality_control/10_compare_with_historical.py",
]
TIE_BREAK_STAGES = ("05_", "06_", "07_")


def main() -> None:
    """Execute each stage in order, stopping at the first failure."""
    parser = u.make_parser(__doc__)
    parser.add_argument("--tie-break", choices=["documented", "historical"], default="documented")
    parser.add_argument("--skip-excel", action="store_true", help="run without openpyxl")
    args = parser.parse_args()
    for number, stage in enumerate(STAGES, 1):
        if args.skip_excel and "09_" in stage:
            continue
        command = [sys.executable, str(SCRIPTS / stage), "--root", str(args.root)]
        if Path(stage).name.startswith(TIE_BREAK_STAGES):
            command += ["--tie-break", args.tie_break]
        u.log.info("[%d/%d] %s", number, len(STAGES), stage)
        sys.stderr.flush()
        if subprocess.run(command).returncode != 0:
            raise u.PipelineError(f"Pipeline stopped: {stage} failed")
    u.log.info("Pipeline completed successfully")


if __name__ == "__main__":
    u.run_cli(main)
