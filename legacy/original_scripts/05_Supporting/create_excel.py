import csv
from pathlib import Path
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

folder = Path.home() / "orientia_project/Core_Proteome_Results"
output = folder / "Orientia_Core_Proteome_Analysis.xlsx"

files = [
    ("All Orthogroups", "All_Orthogroups_Annotated.tsv"),
    ("Core 90%", "Core_90_Percent.tsv"),
    ("Core 95%", "Core_95_Percent.tsv"),
    ("Core 100%", "Core_100_Percent.tsv"),
    ("Single-copy Core", "Single_Copy_Core.tsv"),
]

wb = Workbook()
ws = wb.active
ws.title = "Summary"

summary = [
    ["ORIENTIA TSUTSUGAMUSHI CORE PROTEOME ANALYSIS"],
    ["Analysis", "Number"],
    ["Total orthogroups", 4393],
    ["90% core (18/20)", 505],
    ["95% core (19/20)", 346],
    ["100% core (20/20)", 140],
    ["Single-copy core", 87],
    ["Organism", "Orientia tsutsugamushi"],
    ["Dataset", "20 protein FASTA files"],
    ["Software", "OrthoFinder v3.2"],
    ["Core definition", "At least one protein in the specified number of strains"],
    ["Single-copy definition", "Exactly one protein in every strain"],
    ["Annotation note", "Original annotations retained; conflicting annotations require validation."],
    ["Strain note", "Original FASTA file identifiers are retained; confirm strain identities using assembly metadata."]
]

for row in summary:
    ws.append(row)

for name, filename in files:
    sheet = wb.create_sheet(name)
    with open(folder / filename, encoding="utf-8") as f:
        for row in csv.reader(f, delimiter="\t"):
            sheet.append(row)

    sheet.freeze_panes = "B2"
    sheet.auto_filter.ref = sheet.dimensions

    for cell in sheet[1]:
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor="17365D")
        cell.alignment = Alignment(wrap_text=True)

    for col in sheet.columns:
        letter = get_column_letter(col[0].column)
        width = min(max(max(len(str(c.value or "")) for c in col) + 2, 14), 45)
        sheet.column_dimensions[letter].width = width

    for row in sheet.iter_rows(min_row=2):
        for cell in row:
            cell.alignment = Alignment(vertical="top", wrap_text=True)

ws.merge_cells("A1:B1")
ws["A1"].font = Font(bold=True, color="FFFFFF", size=15)
ws["A1"].fill = PatternFill("solid", fgColor="17365D")
ws["A1"].alignment = Alignment(horizontal="center")
ws.column_dimensions["A"].width = 48
ws.column_dimensions["B"].width = 100

for cell in ws[2]:
    cell.font = Font(bold=True, color="FFFFFF")
    cell.fill = PatternFill("solid", fgColor="4472C4")

wb.save(output)

print("SUCCESS: Excel workbook created!")
print("File:", output)
print("Sheets:", ", ".join(wb.sheetnames))
