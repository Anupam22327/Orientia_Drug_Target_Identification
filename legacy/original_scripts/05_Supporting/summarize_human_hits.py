import csv
from collections import defaultdict

fasta = "Step4_53_Candidate_Proteins.faa"
blast = "Human_Homology/Orientia_vs_Human_BLASTP.tsv"

queries = {}

with open(fasta) as f:
    for line in f:
        if line.startswith(">"):
            q = line[1:].strip()
            queries[q] = q.split("|")[0]

hits = defaultdict(list)

with open(blast) as f:
    for line in f:
        x = line.rstrip("\n").split("\t", 9)
        if len(x) < 10:
            continue
        hits[x[0]].append(x)

output = "Human_Homology/Human_Homology_Protein_Summary.tsv"

strong_ogs = set()
hit_queries = set()
strong_queries = set()

with open(output, "w") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow([
        "Query_ID", "Orthogroup", "Human_Hit_Count",
        "Best_Human_Accession", "Best_Human_Description",
        "Best_Percent_Identity", "Best_Query_Coverage",
        "Best_Evalue", "Best_Bitscore",
        "Strong_Homology_Flag"
    ])

    for q, og in queries.items():
        rows = hits.get(q, [])
        best = max(rows, key=lambda r: float(r[8])) if rows else None

        strong = any(
            float(r[2]) >= 30
            and float(r[6]) >= 70
            and float(r[7]) <= 1e-5
            for r in rows
        )

        if rows:
            hit_queries.add(q)

        if strong:
            strong_queries.add(q)
            strong_ogs.add(og)

        if best:
            accession = best[1].split("|")[1] if "|" in best[1] else best[1]
            w.writerow([
                q, og, len(rows), accession, best[9],
                best[2], best[6], best[7], best[8],
                "YES" if strong else "NO"
            ])
        else:
            w.writerow([q, og, 0, "", "", "", "", "", "", "NO"])

print("Total Orientia proteins:", len(queries))
print("Proteins with human BLAST hits:", len(hit_queries))
print("Proteins meeting preliminary strong-hit criteria:", len(strong_queries))
print("Orthogroups with at least one strong hit:", len(strong_ogs))
print("Summary file:", output)
