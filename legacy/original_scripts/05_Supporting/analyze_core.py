import csv
import math
from pathlib import Path

base = Path.home() / "orientia_project/input/OrthoFinder/Results_Nov04"

orthogroup_file = base / "Orthogroups/Orthogroups.tsv"
sequence_file = base / "WorkingDirectory/SequenceIDs.txt"

# Map protein accessions to their annotated names
protein_names = {}

with open(sequence_file) as f:
    for line in f:
        if ":" not in line:
            continue
        _, value = line.split(":", 1)
        parts = value.strip().split(maxsplit=1)
        if parts:
            accession = parts[0]
            description = parts[1] if len(parts) > 1 else "No annotation"
            protein_names[accession] = description

with open(orthogroup_file) as f:
    reader = csv.reader(f, delimiter="\t")
    header = next(reader)
    strains = header[1:]
    total = len(strains)

    results = {90: [], 95: [], 100: []}

    for row in reader:
        if not row:
            continue

        og = row[0]
        cells = row[1:]
        present = sum(bool(cell.strip()) for cell in cells)

        for threshold in results:
            required = math.ceil(total * threshold / 100)

            if present >= required:
                members = []
                names = set()

                for strain, cell in zip(strains, cells):
                    accessions = [
                        x.strip() for x in cell.split(",") if x.strip()
                    ]

                    for accession in accessions:
                        name = protein_names.get(accession, "Name not found")
                        members.append(
                            f"{strain}:{accession} [{name}]"
                        )
                        names.add(name)

                results[threshold].append([
                    og,
                    present,
                    total,
                    "; ".join(members),
                    "; ".join(sorted(names))
                ])

# Save separate result files
for threshold, rows in results.items():
    output = base / f"Core_Orthogroups_{threshold}percent.tsv"

    with open(output, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow([
            "Orthogroup",
            "Strains_Present",
            "Total_Strains",
            "Protein_Accessions_and_Names",
            "Annotated_Protein_Names"
        ])
        writer.writerows(rows)

    print(f"{threshold}% core orthogroups: {len(rows)}")

print("\nAnalysis completed!")
print("Output folder:", base)
