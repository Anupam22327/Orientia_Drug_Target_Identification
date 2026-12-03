import csv
from pathlib import Path
from collections import Counter

base = Path.home() / "orientia_project/input/OrthoFinder/Results_Nov04"

source = base / "Single_Copy_Core_Proteins.tsv"
output = base / "Detailed_Annotation_Report.tsv"

with open(source) as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

with open(output, "w", newline="") as f:
    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "Orthogroup",
        "Total_Strains",
        "Protein_Annotation",
        "Number_of_Proteins",
        "Annotation_Flag"
    ])

    for row in rows:
        annotations = row["Protein_Names"].split("; ")

        cleaned = []

        for a in annotations:
            a = a.split("[")[0].strip()
            a = a.replace("MAG:", "").strip()
            cleaned.append(a)

        counts = Counter(cleaned)

        for name, count in counts.most_common():
            flag = "Hypothetical" if "hypothetical" in name.lower() else "Annotated"

            writer.writerow([
                row["Orthogroup"],
                row["Strains_Present"],
                name,
                count,
                flag
            ])

print("Detailed report created:", output)
