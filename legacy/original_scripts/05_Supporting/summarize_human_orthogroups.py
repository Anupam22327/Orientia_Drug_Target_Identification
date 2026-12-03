import csv
from collections import defaultdict

source = "Human_Homology/Human_Homology_Protein_Summary.tsv"
candidate_file = "Step4_candidate_OGs.txt"

groups = defaultdict(list)

with open(candidate_file) as f:
    orthogroups = [x.strip() for x in f if x.strip()]

with open(source) as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        groups[row["Orthogroup"]].append(row)

output = "Human_Homology/Human_Homology_Orthogroup_Summary.tsv"

with open(output, "w") as f:
    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "Orthogroup",
        "Total_Orientia_Proteins",
        "Proteins_With_Human_Hits",
        "Strong_Homology_Proteins",
        "Best_Human_Protein",
        "Best_Human_Description",
        "Best_Percent_Identity",
        "Best_Query_Coverage",
        "Best_Evalue",
        "Best_Bitscore",
        "Orthogroup_Flag"
    ])

    for og in orthogroups:
        rows = groups.get(og, [])
        with_hits = [r for r in rows if int(r["Human_Hit_Count"]) > 0]
        strong = [r for r in rows if r["Strong_Homology_Flag"] == "YES"]

        best = max(with_hits, key=lambda r: float(r["Best_Bitscore"])) if with_hits else None

        writer.writerow([
            og,
            len(rows),
            len(with_hits),
            len(strong),
            best["Best_Human_Accession"] if best else "",
            best["Best_Human_Description"] if best else "",
            best["Best_Percent_Identity"] if best else "",
            best["Best_Query_Coverage"] if best else "",
            best["Best_Evalue"] if best else "",
            best["Best_Bitscore"] if best else "",
            "FLAGGED" if strong else "NO_STRONG_HIT"
        ])

print("Orthogroups processed:", len(orthogroups))
print("Orthogroups with strong hits:", sum(bool([r for r in groups.get(og, []) if r["Strong_Homology_Flag"] == "YES"]) for og in orthogroups))
print("Output:", output)
