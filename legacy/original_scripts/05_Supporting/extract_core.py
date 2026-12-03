import csv
from pathlib import Path

base = Path.home() / "orientia_project/input/OrthoFinder/Results_Nov04"
out = Path.home() / "orientia_project/Core_Proteome_Results"
out.mkdir(exist_ok=True)

# Read protein accession-to-description mapping
annotations = {}
with open(base / "WorkingDirectory/SequenceIDs.txt") as f:
    for line in f:
        if ":" in line:
            _, desc = line.split(":", 1)
            parts = desc.strip().split(maxsplit=1)
            if len(parts) == 2:
                annotations[parts[0]] = parts[1]

# Read orthogroup gene counts
with open(base / "Orthogroups/Orthogroups.GeneCount.tsv") as f:
    counts = list(csv.DictReader(f, delimiter="\t"))

# Read orthogroup accession membership
with open(base / "Orthogroups/Orthogroups.tsv") as f:
    memberships = {
        row["Orthogroup"]: row
        for row in csv.DictReader(f, delimiter="\t")
    }

species = [
    c for c in counts[0]
    if c not in ("Orthogroup", "Total")
]

results = []

for row in counts:
    og = row["Orthogroup"]
    gene_counts = {s: int(row[s]) for s in species}
    present = sum(n > 0 for n in gene_counts.values())

    member_row = memberships[og]
    accessions = []
    descriptions = set()

    for s in species:
        ids = [
            x.strip() for x in member_row[s].split(",") if x.strip()
        ]
        for accession in ids:
            accessions.append(f"{s}: {accession}")
            descriptions.add(
                annotations.get(accession, "Description not found")
            )

    single_copy = all(n == 1 for n in gene_counts.values())

    result = {
        "Orthogroup": og,
        "Strains_present": present,
        "Total_strains": len(species),
        "Presence_percent": round(100 * present / len(species), 1),
        "Core_90_percent": present >= 18,
        "Core_95_percent": present >= 19,
        "Core_100_percent": present == 20,
        "Single_copy_core": single_copy,
        "Protein_annotations": " | ".join(sorted(descriptions)),
        "Protein_accessions_by_strain": " | ".join(accessions),
        "Copy_numbers_by_strain": " | ".join(
            f"{s}:{gene_counts[s]}" for s in species
        ),
    }
    results.append(result)

fields = list(results[0].keys())

def save(filename, data):
    with open(out / filename, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(data)

save("All_Orthogroups_Annotated.tsv", results)
save("Core_90_Percent.tsv", [r for r in results if r["Core_90_percent"]])
save("Core_95_Percent.tsv", [r for r in results if r["Core_95_percent"]])
save("Core_100_Percent.tsv", [r for r in results if r["Core_100_percent"]])
save("Single_Copy_Core.tsv", [r for r in results if r["Single_copy_core"]])

print("Analysis completed!")
print("Total orthogroups:", len(results))
print("90% core:", sum(r["Core_90_percent"] for r in results))
print("95% core:", sum(r["Core_95_percent"] for r in results))
print("100% core:", sum(r["Core_100_percent"] for r in results))
print("Single-copy core:", sum(r["Single_copy_core"] for r in results))
print("Output folder:", out)
