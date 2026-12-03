#!/usr/bin/env python3
"""Stage 2: summarise OrthoFinder orthogroups and core proteomes.

Core 90/95/100 % means at least one protein in >= 18/19/20 of 20 proteomes.
Single-copy core means exactly one protein in every proteome. Annotations come
from the proteome FASTA headers.

Usage:  python scripts/orthology/02_summarize_orthofinder.py
Output: results/orthology/recreated/
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import orientia_utils as u  # noqa: E402

COLUMNS = ["Orthogroup", "Strains_Present", "Total_Strains", "Presence_Percent",
           "Total_Genes", "Core_90_percent", "Core_95_percent", "Core_100_percent",
           "Single_Copy_Core", "Protein_Annotations", "Protein_Accessions_By_Strain",
           "Copy_Numbers_By_Strain"]


def classify(counts: list[int]) -> dict:
    """Classify one orthogroup from its per-proteome gene counts."""
    if not counts or min(counts) < 0:
        raise u.PipelineError("Gene counts must be a non-empty list of non-negative integers")
    total, present = len(counts), sum(c > 0 for c in counts)
    result = {"Strains_Present": present, "Total_Strains": total,
              "Presence_Percent": round(100 * present / total, 1), "Total_Genes": sum(counts)}
    for percent in (90, 95, 100):
        result[f"Core_{percent}_percent"] = present >= math.ceil(total * percent / 100)
    result["Single_Copy_Core"] = all(c == 1 for c in counts)
    return result


def summarize(gene_counts: Path, orthogroups: Path, proteomes: Path) -> list[dict]:
    """Join gene counts, membership and annotations, checking consistency."""
    counts = u.read_tsv(gene_counts, ["Orthogroup", "Total"])
    membership = {r["Orthogroup"]: r for r in u.read_tsv(orthogroups, ["Orthogroup"])}
    files = u.proteome_files(proteomes)
    species = [f.stem for f in files]
    descriptions = {r.token: u.description_of(r.header) for f in files for r in u.read_fasta(f)}
    if not counts or set(membership) != {r["Orthogroup"] for r in counts}:
        raise u.PipelineError("GeneCount and Orthogroups tables list different orthogroups")
    results = []
    for row in counts:
        og = row["Orthogroup"]
        absent = [s for s in species if s not in row or s not in membership[og]]
        if absent:
            raise u.PipelineError(f"Missing proteome column(s): {', '.join(absent)}")
        try:
            numbers = [int(row[s]) for s in species]
            declared = int(row["Total"])
        except ValueError as error:
            raise u.PipelineError(f"{og}: non-integer gene count") from error
        accessions, names, by_strain = [], set(), []
        for name, number in zip(species, numbers):
            ids = [x.strip() for x in membership[og][name].split(",") if x.strip()]
            if len(ids) != number:
                raise u.PipelineError(f"{og}/{name}: count {number} but {len(ids)} members")
            for accession in ids:
                if accession not in descriptions:
                    raise u.PipelineError(f"{og}: unknown accession {accession}")
                accessions.append(f"{name}: {accession}")
                names.add(descriptions[accession])
        if sum(numbers) != declared:
            raise u.PipelineError(f"{og}: Total column disagrees with per-proteome counts")
        for name, number in zip(species, numbers):
            by_strain.append(f"{name}:{number}")
        results.append({"Orthogroup": og, **classify(numbers),
                        "Protein_Annotations": " | ".join(sorted(names)),
                        "Protein_Accessions_By_Strain": " | ".join(accessions),
                        "Copy_Numbers_By_Strain": " | ".join(by_strain)})
    return results


def main() -> None:
    """Command-line entry point."""
    root = u.make_parser(__doc__).parse_args().root
    raw = root / "data/raw/orthofinder"
    out = root / "results/orthology/recreated"
    results = summarize(raw / "Orthogroups.GeneCount.tsv", raw / "Orthogroups.tsv",
                        root / "data/raw/proteomes")
    single = {r["Orthogroup"] for r in results if r["Single_Copy_Core"]}
    listed = set(u.require_file(raw / "Orthogroups_SingleCopyOrthologs.txt").read_text().split())
    if single != listed:
        raise u.PipelineError("Computed single-copy set differs from OrthoFinder's list")
    u.write_tsv(out / "All_Orthogroups_Annotated.tsv", COLUMNS, results)
    summary = [{"Category": "Total orthogroups", "Orthogroups": len(results)}]
    for label, key in (("Core 90 percent", "Core_90_percent"), ("Core 95 percent", "Core_95_percent"),
                       ("Core 100 percent", "Core_100_percent"), ("Single-copy core", "Single_Copy_Core")):
        subset = [r for r in results if r[key]]
        u.write_tsv(out / (label.replace(" ", "_").replace("-", "_") + ".tsv"), COLUMNS, subset)
        summary.append({"Category": label, "Orthogroups": len(subset)})
    u.write_tsv(out / "Orthology_Summary.tsv", ["Category", "Orthogroups"], summary)
    for row in summary:
        u.log.info("%s: %d", row["Category"], row["Orthogroups"])


if __name__ == "__main__":
    u.run_cli(main)
