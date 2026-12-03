#!/usr/bin/env python3

"""
Filter Orientia-vs-DEG BLASTP hits.

Criteria:
    Percent identity >= 30
    Query coverage >= 70
    E-value <= 1e-5

Also compares the recreated results with the historical
filtered dataset when it is available.
"""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

INPUT = ROOT / "results/essentiality/DEG_BLASTP_all_hits.tsv"
OUTPUT = ROOT / "results/essentiality/DEG_BLASTP_filtered_recreated.tsv"
ORIGINAL = ROOT / "results/essentiality/DEG_BLASTP_filtered.tsv"

MIN_IDENTITY = 30.0
MIN_COVERAGE = 70.0
MAX_EVALUE = 1e-5


def main():
    if not INPUT.exists():
        raise FileNotFoundError(f"Input file not found: {INPUT}")

    filtered = []

    with open(INPUT) as handle:
        for line in handle:
            if not line.strip():
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) < 9:
                continue

            identity = float(fields[2])
            coverage = float(fields[6])
            evalue = float(fields[7])

            if (
                identity >= MIN_IDENTITY
                and coverage >= MIN_COVERAGE
                and evalue <= MAX_EVALUE
            ):
                filtered.append(line.rstrip("\n"))

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    with open(OUTPUT, "w") as handle:
        for record in filtered:
            handle.write(record + "\n")

    print("DEG filtering completed")
    print("Input:", INPUT)
    print("Filtered hits:", len(filtered))
    print("Output:", OUTPUT)

    if ORIGINAL.exists():
        with open(ORIGINAL) as handle:
            original = {
                line.rstrip("\n")
                for line in handle if line.strip()
            }

        recreated = set(filtered)

        print("\nHistorical result comparison")
        print("Original records:", len(original))
        print("Recreated records:", len(recreated))
        print("Missing records:", len(original - recreated))
        print("Additional records:", len(recreated - original))
        print("Exact match:", original == recreated)


if __name__ == "__main__":
    main()
