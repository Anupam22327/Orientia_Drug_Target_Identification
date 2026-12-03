import pandas as pd

input_file = "Human_Homology/Human_Homology_Orthogroup_Summary.tsv"
output_file = "Human_Homology/Orientia_Human_Homology_Analysis.xlsx"

df = pd.read_csv(input_file, sep="\t")

flagged = df[df["Orthogroup_Flag"] == "FLAGGED"].copy()
non_flagged = df[df["Orthogroup_Flag"] == "NO_STRONG_HIT"].copy()

with pd.ExcelWriter(output_file, engine="openpyxl") as writer:
    df.to_excel(writer, sheet_name="All_53_Orthogroups", index=False)
    flagged.to_excel(writer, sheet_name="Flagged_22_OGs", index=False)
    non_flagged.to_excel(writer, sheet_name="Non_Flagged_31_OGs", index=False)

    notes = pd.DataFrame({
        "Parameter": [
            "Total orthogroups",
            "Total Orientia proteins",
            "Orthogroups with strong human hits",
            "Orthogroups without strong human hits",
            "Identity threshold",
            "Query coverage threshold",
            "E-value threshold",
            "Interpretation"
        ],
        "Value": [
            len(df),
            df["Total_Orientia_Proteins"].sum(),
            len(flagged),
            len(non_flagged),
            ">=30%",
            ">=70%",
            "<=1e-5",
            "Preliminary BLASTP screening; not experimental validation"
        ]
    })
    notes.to_excel(writer, sheet_name="Methods_and_Notes", index=False)

    for ws in writer.book.worksheets:
        ws.freeze_panes = "A2"
        ws.auto_filter.ref = ws.dimensions

        for column in ws.columns:
            max_length = max(len(str(cell.value or "")) for cell in column)
            ws.column_dimensions[column[0].column_letter].width = min(max_length + 2, 55)

print("Excel workbook created successfully!")
print("All orthogroups:", len(df))
print("Flagged:", len(flagged))
print("Non-flagged:", len(non_flagged))
print("File:", output_file)
