import csv
from pathlib import Path

base = Path.home() / "orientia_project/input/OrthoFinder/Results_Nov04"
og_file = base / "Orthogroups/Orthogroups.tsv"
seq_file = base / "WorkingDirectory/SequenceIDs.txt"

names = {}

with open(seq_file) as f:
    for line in f:
        if ":" not in line:
            continue
        _, value = line.split(":", 1)
        parts = value.strip().split(maxsplit=1)
        if parts:
            names[parts[0]] = parts[1] if len(parts) > 1 else "No annotation"

output = base / "Single_Copy_Core_Proteins.tsv"
count = 0

with open(og_file) as f, open(output, "w", newline="") as out:
    reader = csv.reader(f, delimiter="\t")
    header = next(reader)
    strains = header[1:]

    writer = csv.writer(out, delimiter="\t")
    writer.writerow([
        "Orthogroup",
        "Strains_Present",
        "Protein_Accessions",
        "Protein_Names"
    ])

    for row in reader:
        if not row:
            continue

        cells = row[1:]
        proteins = []
        valid = len(cells) == len(strains)

        for cell in cells:
            accessions = [x.strip() for x in cell.split(",") if x.strip()]
            if len(accessions) != 1:
                valid = False
                break
            proteins.append(accessions[0])

        if valid:
            annotations = [names.get(x, "Name not found") for x in proteins]
            writer.writerow([
                row[0],
                len(strains),
                "; ".join(proteins),
                "; ".join(annotations)
            ])
            count += 1

print("Single-copy core orthogroups:", count)
print("Saved to:", output)
