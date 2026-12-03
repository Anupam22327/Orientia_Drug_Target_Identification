#!/usr/bin/env python3

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

INPUT = ROOT / "results/essentiality/DEG_BLASTP_annotated.tsv"
OUTPUT = ROOT / "results/essentiality/DEG_BLASTP_best_per_query_recreated.tsv"

def ranking(row):
    return (
        -float(row["Bit_Score"]),
        float(row["Evalue"]),
        -float(row["Identity"]),
        -float(row["Query_Coverage"]),
        row["DEG_ID"]
    )

def main():
    best_hits = {}

    with open(INPUT) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            query = row["Orientia_Protein"]

            if query not in best_hits or ranking(row) < ranking(best_hits[query]):
                best_hits[query] = row

    with open(OUTPUT, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=list(best_hits.values())[0].keys(),
            delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(best_hits.values())

    print("Best-hit selection completed")
    print("Unique Orientia proteins:", len(best_hits))
    print("Tie-breaking: bit score, E-value, identity, coverage, DEG ID")
    print("Output:", OUTPUT)

if __name__ == "__main__":
    main()
