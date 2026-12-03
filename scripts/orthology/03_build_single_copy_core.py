#!/usr/bin/env python3
"""Stage 3: build the single-copy core protein dataset.

Selects orthogroups with exactly one protein in every proteome, extracts their
sequences from the source proteomes, and writes annotation tables.

Usage:  python scripts/orthology/03_build_single_copy_core.py
Output: results/orthology/recreated/
"""
from __future__ import annotations

import re
from collections import Counter
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import orientia_utils as u  # noqa: E402

MASTER = ["Orthogroup_ID", "Strains_Present", "Protein_Accessions",
          "Representative_Protein_Name", "Original_Protein_Annotations", "Annotation_Notes"]
DETAILS = ["Orthogroup_ID", "Strain_or_Source", "Source_FASTA", "Accession", "Protein_Name",
           "Sequence_Length_aa", "Annotation_Notes", "Protein_Sequence"]


def clean_name(name: str) -> str:
    """Remove 'MAG:' prefixes, bracketed organism text and a 'partial' suffix."""
    name = re.sub(r"^MAG:\s*", "", name, flags=re.I)
    name = re.sub(r"\s*\[.*\]", "", name)
    return re.sub(r",?\s*partial$", "", name.strip(), flags=re.I).strip()


def annotation_flags(names: list[str]) -> list[str]:
    """Flag annotation features that warrant manual functional review."""
    flags = []
    if any("partial" in n.lower() for n in names):
        flags.append("Partial annotation present")
    if any("MAG:" in n for n in names):
        flags.append("MAG-derived annotation present")
    if any("hypothetical" in n.lower() for n in names):
        flags.append("Hypothetical annotation present")
    if len({clean_name(n).lower() for n in names}) > 1:
        flags.append("Annotation variation; functional review needed")
    return flags


def build(orthogroups: Path, proteomes: Path):
    """Return (master rows, detail rows, FASTA records, annotation counts)."""
    files = u.proteome_files(proteomes)
    source = {f.stem: {r.token: r for r in u.read_fasta(f)} for f in files}
    rows = u.read_tsv(orthogroups, ["Orthogroup", *source])
    columns = [c for c in rows[0] if c != "Orthogroup"] if rows else []
    master, details, fasta, counts = [], [], [], []
    for row in rows:
        cells = [[x.strip() for x in row[c].split(",") if x.strip()] for c in columns]
        if any(len(cell) != 1 for cell in cells):
            continue
        og = row["Orthogroup"]
        accessions, names = [], []
        for column, (accession,) in zip(columns, cells):
            record = source[column].get(accession)
            if record is None:
                raise u.PipelineError(f"{og}: {accession} not found in {column}.faa")
            filename = f"{column}.faa"
            strain = u.strain_label(record.header, filename)
            name = u.description_of(record.header)
            accessions.append(accession)
            names.append(name)
            flags = [label for label, hit in (("Partial", "partial" in name.lower()),
                                              ("MAG-derived", "MAG:" in name),
                                              ("Hypothetical", "hypothetical" in name.lower())) if hit]
            details.append({"Orthogroup_ID": og, "Strain_or_Source": strain,
                            "Source_FASTA": filename, "Accession": accession,
                            "Protein_Name": name, "Sequence_Length_aa": len(record.sequence),
                            "Annotation_Notes": "; ".join(flags) or "No flagged annotation",
                            "Protein_Sequence": record.sequence})
            fasta.append(u.FastaRecord(f"{og}|{strain}|{accession}", record.sequence))
        cleaned = [clean_name(n) for n in names]
        master.append({"Orthogroup_ID": og, "Strains_Present": len(columns),
                       "Protein_Accessions": "; ".join(accessions),
                       "Representative_Protein_Name": u.most_common(cleaned),
                       "Original_Protein_Annotations": "; ".join(names),
                       "Annotation_Notes": "; ".join(annotation_flags(names)) or "No flagged annotation"})
        for name, number in Counter(cleaned).most_common():
            counts.append({"Orthogroup": og, "Protein_Annotation": name, "Number_of_Proteins": number,
                           "Annotation_Flag": "Hypothetical" if "hypothetical" in name.lower()
                           else "Annotated"})
    if not master:
        raise u.PipelineError("No single-copy core orthogroups found")
    return master, details, fasta, counts


def main() -> None:
    """Command-line entry point."""
    root = u.make_parser(__doc__).parse_args().root
    out = root / "results/orthology/recreated"
    master, details, fasta, counts = build(root / "data/raw/orthofinder/Orthogroups.tsv",
                                           root / "data/raw/proteomes")
    u.write_tsv(out / "Single_Copy_Core_Orthogroup_Master.tsv", MASTER, master)
    u.write_tsv(out / "Single_Copy_Core_Protein_Details.tsv", DETAILS, details)
    u.write_tsv(out / "Single_Copy_Core_Annotation_Counts.tsv",
                ["Orthogroup", "Protein_Annotation", "Number_of_Proteins", "Annotation_Flag"], counts)
    u.write_fasta(out / f"Single_Copy_Core_Proteins_{len(master)}_OGs.faa", fasta)
    u.log.info("Single-copy core: %d orthogroups, %d proteins", len(master), len(fasta))


if __name__ == "__main__":
    u.run_cli(main)
