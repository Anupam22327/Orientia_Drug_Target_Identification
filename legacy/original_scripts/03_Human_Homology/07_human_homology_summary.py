#!/usr/bin/env python3

import csv
from pathlib import Path
from collections import defaultdict

ROOT = Path(__file__).resolve().parents[1]

FASTA = ROOT / "results/essentiality/DEG_53_Candidate_Proteins.faa"
BLAST = ROOT / "results/human_homology/Orientia_vs_Human_BLASTP.tsv"

PROTEIN_OUT = ROOT / "results/human_homology/Human_Homology_Protein_Summary_recreated.tsv"
OG_OUT = ROOT / "results/human_homology/Human_Homology_Orthogroup_Summary_recreated.tsv"
NO_HIT_OUT = ROOT / "results/human_homology/Human_No_Qualifying_Hit_Orthogroups_recreated.tsv"

IDENTITY = 30.0
COVERAGE = 70.0
EVALUE = 1e-5

def accession(s):
    parts = s.split("|")
    return parts[1] if len(parts) >= 3 else s

def main():
    proteins = {}

    with open(FASTA) as f:
        for line in f:
            if line.startswith(">"):
                query = line[1:].strip().split()[0]
                proteins[query] = query.split("|")[0]

    hits = defaultdict(list)

    with open(BLAST) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue

            hits[p[0]].append({
                "accession": accession(p[1]),
                "identity": float(p[2]),
                "coverage": float(p[6]),
                "evalue": float(p[7]),
                "bitscore": float(p[8]),
                "description": p[9]
            })

    protein_rows = []

    for query, og in proteins.items():
        rows = hits.get(query, [])

        best = max(
            rows,
            key=lambda r: (r["bitscore"], -r["evalue"], r["identity"], r["coverage"]),
            default=None
        )

        strong = any(
            r["identity"] >= IDENTITY
            and r["coverage"] >= COVERAGE
            and r["evalue"] <= EVALUE
            for r in rows
        )

        protein_rows.append({
            "Query_ID": query,
            "Orthogroup": og,
            "Human_Hit_Count": len(rows),
            "Best_Human_Accession": best["accession"] if best else "",
            "Best_Human_Description": best["description"] if best else "",
            "Best_Percent_Identity": best["identity"] if best else "",
            "Best_Query_Coverage": best["coverage"] if best else "",
            "Best_Evalue": best["evalue"] if best else "",
            "Best_Bitscore": best["bitscore"] if best else "",
            "Strong_Homology_Flag": "YES" if strong else "NO"
        })

    protein_columns = list(protein_rows[0].keys())

    with open(PROTEIN_OUT, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=protein_columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(protein_rows)

    grouped = defaultdict(list)
    for row in protein_rows:
        grouped[row["Orthogroup"]].append(row)

    og_columns = [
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
    ]

    og_rows = []
    no_hit_ogs = []

    for og, rows in grouped.items():
        with_hits = [r for r in rows if int(r["Human_Hit_Count"]) > 0]
        strong_count = sum(r["Strong_Homology_Flag"] == "YES" for r in rows)

        best = max(
            with_hits,
            key=lambda r: (float(r["Best_Bitscore"]), -float(r["Best_Evalue"])),
            default=None
        )

        flag = "FLAGGED" if strong_count else "NO_STRONG_HIT"

        if not strong_count:
            no_hit_ogs.append(og)

        og_rows.append({
            "Orthogroup": og,
            "Total_Orientia_Proteins": len(rows),
            "Proteins_With_Human_Hits": len(with_hits),
            "Strong_Homology_Proteins": strong_count,
            "Best_Human_Protein": best["Best_Human_Accession"] if best else "",
            "Best_Human_Description": best["Best_Human_Description"] if best else "",
            "Best_Percent_Identity": best["Best_Percent_Identity"] if best else "",
            "Best_Query_Coverage": best["Best_Query_Coverage"] if best else "",
            "Best_Evalue": best["Best_Evalue"] if best else "",
            "Best_Bitscore": best["Best_Bitscore"] if best else "",
            "Orthogroup_Flag": flag
        })

    with open(OG_OUT, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=og_columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(og_rows)

    with open(NO_HIT_OUT, "w") as f:
        f.write("Orthogroup\n")
        for og in sorted(no_hit_ogs):
            f.write(og + "\n")

    print("Human homology summary completed")
    print("Candidate proteins:", len(proteins))
    print("Proteins with human hits:", sum(bool(hits.get(q)) for q in proteins))
    print("Orthogroups:", len(grouped))
    print("Orthogroups without human hits:", len(no_hit_ogs))
    print("Protein summary:", PROTEIN_OUT)
    print("Orthogroup summary:", OG_OUT)
    print("No-hit list:", NO_HIT_OUT)

if __name__ == "__main__":
    main()
