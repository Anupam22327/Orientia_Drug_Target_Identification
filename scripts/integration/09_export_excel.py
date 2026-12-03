#!/usr/bin/env python3
"""Export the recreated result tables to one formatted Excel workbook.

Requires openpyxl (see requirements.txt).

Usage:  python scripts/integration/09_export_excel.py
Output: results/final_candidates/recreated/Orientia_Analysis_Summary.xlsx
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import orientia_utils as u  # noqa: E402

SHEETS = [
    ("Orthology_Summary", "orthology/recreated/Orthology_Summary.tsv"),
    ("Single_Copy_Core", "orthology/recreated/Single_Copy_Core_Orthogroup_Master.tsv"),
    ("DEG_Orthogroups", "essentiality/recreated/DEG_Orthogroup_Essentiality_Summary.tsv"),
    ("Human_Orthogroups", "human_homology/recreated/Human_Homology_Orthogroup_Summary.tsv"),
    ("Human_Sensitivity", "human_homology/recreated/Human_Screen_Sensitivity.tsv"),
    ("Final_Candidates", "final_candidates/recreated/Final_Prioritized_Drug_Target_Candidates.tsv"),
    ("Excluded", "final_candidates/recreated/Excluded_Human_Homology_Flagged.tsv"),
]
NOTES = [
    ("DEG and human thresholds", "identity >= 30 %, query coverage >= 70 %, E-value <= 1e-5"),
    ("Candidate rule", "DEG hit in all 20 proteomes and no strong human hit in any member"),
    ("Interpretation", "Computational screening only; not experimental validation"),
]


def convert(value: str):
    """Convert numeric text to int/float for Excel; leave other text unchanged."""
    for kind in (int, float):
        try:
            return kind(value)
        except ValueError:
            continue
    return value


def export(results: Path, target: Path) -> int:
    """Write the workbook and return the number of sheets."""
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Alignment, Font, PatternFill
        from openpyxl.utils import get_column_letter
    except ImportError as error:
        raise u.PipelineError("openpyxl is missing: pip install -r requirements.txt") from error
    book = Workbook()
    notes = book.active
    notes.title = "Notes"
    for row in [("Item", "Description"), *NOTES]:
        notes.append(row)
    for title, relative in SHEETS:
        rows = u.read_tsv(results / relative)
        if not rows:
            raise u.PipelineError(f"No data rows in {relative}")
        sheet = book.create_sheet(title)
        sheet.append(list(rows[0]))
        for row in rows:
            sheet.append([convert(v) for v in row.values()])
    for sheet in book.worksheets:
        sheet.freeze_panes = "B2"
        sheet.auto_filter.ref = sheet.dimensions
        for cell in sheet[1]:
            cell.font = Font(bold=True, color="FFFFFF")
            cell.fill = PatternFill("solid", fgColor="17365D")
            cell.alignment = Alignment(wrap_text=True, vertical="top")
        for column in sheet.columns:
            width = max(len(str(c.value if c.value is not None else "")) for c in column)
            sheet.column_dimensions[get_column_letter(column[0].column)].width = min(max(width + 2, 12), 60)
    target.parent.mkdir(parents=True, exist_ok=True)
    book.save(target)
    return len(book.sheetnames)


def main() -> None:
    """Command-line entry point."""
    root = u.make_parser(__doc__).parse_args().root
    target = root / "results/final_candidates/recreated/Orientia_Analysis_Summary.xlsx"
    u.log.info("Wrote %d sheets to %s", export(root / "results", target), target)


if __name__ == "__main__":
    u.run_cli(main)
