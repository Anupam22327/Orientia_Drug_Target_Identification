#!/usr/bin/env python3

import csv
from pathlib import Path
from collections import defaultdict

ROOT = Path(__file__).resolve().parents[1]

INPUT = ROOT / "results/essentiality/DEG_BLASTP_best_per_query_recreated.tsv"
OUTPUT = ROOT / "results/essentiality/DEG_Orthogroup_Essentiality_Summary_recreated.tsv"

def ranking(row):
    return (
        -float(row["Bit_Score"]),
        float(row["Evalue"]),
        -float(row["Identity"]),
        -float(row["Query_Coverage"]),
        row["DEG_ID"]
    )

def main():
    groups = defaultdict(list)

    with open(INPUT) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            og = row["Orientia_Protein"].split("|")[0]
            groups[og].append(row)

    columns = [
        "Orthogroup",
        "Strains_With_DEG_Hit",
        "Protein_Hits",
        "Average_Identity",
        "Average_Coverage",
        "Best_Bit_Score",
        "Best_DEG_ID",
        "Best_Gene_Name",
        "Best_Function",
        "Best_Organism"
    ]

    with open(OUTPUT, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns, delimiter="\t")
        writer.writeheader()

        for og, rows in groups.items():
            strains = {
                r["Orientia_Protein"].split("|")[1]
                for r in rows
            }

            best = min(rows, key=ranking)

            writer.writerow({
                "Orthogroup": og,
                "Strains_With_DEG_Hit": len(strains),
                "Protein_Hits": len(rows),
                "Average_Identity": round(
                    sum(float(r["Identity"]) for r in rows) / len(rows), 4
                ),
                "Average_Coverage": round(
                    sum(float(r["Query_Coverage"]) for r in rows) / len(rows), 2
                ),
                "Best_Bit_Score": best["Bit_Score"],
                "Best_DEG_ID": best["DEG_ID"],
                "Best_Gene_Name": best["Gene_Name"],
                "Best_Function": best["Function"],
                "Best_Organism": best["Organism"]
            })

    print("Essentiality summary completed")
    print("Orthogroups processed:", len(groups))
    print("Output:", OUTPUT)

if __name__ == "__main__":
    main()
