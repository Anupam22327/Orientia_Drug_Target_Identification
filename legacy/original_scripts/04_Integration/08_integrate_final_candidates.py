#!/usr/bin/env python3

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

BASE = ROOT / "results"
CANDIDATE_LIST = BASE / "final_candidates/Step4_32_No_Human_Hit_OGs.txt"
ESSENTIALITY = BASE / "essentiality/DEG_Orthogroup_Essentiality_Summary.tsv"
HUMAN = BASE / "human_homology/Human_Homology_Orthogroup_Summary.tsv"
FASTA = BASE / "essentiality/DEG_53_Candidate_Proteins.faa"

OUT_TABLE = BASE / "final_candidates/Final_Prioritized_Drug_Target_Candidates.tsv"
OUT_FASTA = BASE / "final_candidates/Final_Prioritized_Candidate_Proteins.faa"
OUT_EXCLUDED = BASE / "final_candidates/Excluded_Human_Homology_Flagged.tsv"

def read_table(path):
    with open(path) as f:
        return {
            row["Orthogroup"]: row
            for row in csv.DictReader(f, delimiter="\t")
        }

def main():
    with open(CANDIDATE_LIST) as f:
        historical = {line.strip() for line in f if line.strip()}

    essential = read_table(ESSENTIALITY)
    human = read_table(HUMAN)

    final = sorted(
        og for og in historical
        if og in essential
        and og in human
        and human[og]["Orthogroup_Flag"] == "NO_STRONG_HIT"
    )

    excluded = sorted(historical - set(final))

    columns = [
        "Orthogroup",
        "Strains_With_DEG_Hit",
        "Protein_Hits",
        "Average_Identity",
        "Average_Coverage",
        "Best_DEG_ID",
        "Best_Gene_Name",
        "Best_Function",
        "Best_Organism",
        "Proteins_With_Human_Hits",
        "Strong_Homology_Proteins",
        "Human_Homology_Flag",
        "Best_Human_Protein",
        "Best_Human_Description"
    ]

    with open(OUT_TABLE, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns, delimiter="\t")
        writer.writeheader()

        for og in final:
            e = essential[og]
            h = human[og]

            writer.writerow({
                "Orthogroup": og,
                "Strains_With_DEG_Hit": e["Strains_With_DEG_Hit"],
                "Protein_Hits": e["Protein_Hits"],
                "Average_Identity": e["Average_Identity"],
                "Average_Coverage": e["Average_Coverage"],
                "Best_DEG_ID": e["Best_DEG_ID"],
                "Best_Gene_Name": e["Best_Gene_Name"],
                "Best_Function": e["Best_Function"],
                "Best_Organism": e["Best_Organism"],
                "Proteins_With_Human_Hits": h["Proteins_With_Human_Hits"],
                "Strong_Homology_Proteins": h["Strong_Homology_Proteins"],
                "Human_Homology_Flag": h["Orthogroup_Flag"],
                "Best_Human_Protein": h["Best_Human_Protein"],
                "Best_Human_Description": h["Best_Human_Description"]
            })

    with open(OUT_EXCLUDED, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["Orthogroup", "Reason"],
            delimiter="\t"
        )
        writer.writeheader()
        for og in excluded:
            reason = (
                "Strong human homology detected"
                if og in human and human[og]["Orthogroup_Flag"] == "FLAGGED"
                else "Missing from essentiality or human-homology summary"
            )
            writer.writerow({"Orthogroup": og, "Reason": reason})

    selected = set(final)
    with open(FASTA) as source, open(OUT_FASTA, "w") as target:
        keep = False
        for line in source:
            if line.startswith(">"):
                query = line[1:].strip().split()[0]
                og = query.split("|")[0]
                keep = og in selected
            if keep:
                target.write(line)

    print("Final integration completed")
    print("Historical candidates:", len(historical))
    print("Prioritized candidates:", len(final))
    print("Excluded candidates:", len(excluded))
    print("Candidate table:", OUT_TABLE)
    print("Candidate FASTA:", OUT_FASTA)
    print("Excluded list:", OUT_EXCLUDED)

if __name__ == "__main__":
    main()
