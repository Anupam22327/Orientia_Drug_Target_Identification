import csv
from pathlib import Path
from collections import Counter

base = Path.home() / "orientia_project/input/OrthoFinder/Results_Nov04"
source = base / "Single_Copy_Core_Proteins.tsv"
output = base / "Single_Copy_Core_Annotation_Summary.tsv"

with open(source) as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

summary = []

for row in rows:
    annotations = row["Protein_Names"].split("; ")
    cleaned = []

    for annotation in annotations:
        annotation = annotation.split("[")[0].strip()
        annotation = annotation.replace("MAG:", "").strip()
        cleaned.append(annotation)

    counts = Counter(cleaned)
    most_common = counts.most_common(1)[0][0]

    hypothetical = any(
        "hypothetical" in name.lower() for name in cleaned
    )

    summary.append([
        row["Orthogroup"],
        most_common,
        len(set(cleaned)),
        "Hypothetical annotation present" if hypothetical else "Annotated"
    ])

with open(output, "w", newline="") as f:
    writer = csv.writer(f, delimiter="\t")
    writer.writerow([
        "Orthogroup",
        "Most_Common_Annotation",
        "Number_of_Different_Annotations",
        "Annotation_Status"
    ])
    writer.writerows(summary)

print("Total single-copy orthogroups:", len(summary))
print("Hypothetical-annotated orthogroups:",
      sum(x[3] == "Hypothetical annotation present" for x in summary))
print("Saved:", output)
