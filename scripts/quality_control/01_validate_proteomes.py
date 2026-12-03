#!/usr/bin/env python3
"""Stage 1: validate the 20 Orientia tsutsugamushi proteomes.

Checks FASTA structure, duplicate accessions, duplicate files and non-standard
residues, and cross-checks protein accessions against the OrthoFinder tables.

Usage:  python scripts/quality_control/01_validate_proteomes.py
Output: data/metadata/proteome_manifest.tsv
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import orientia_utils as u  # noqa: E402

STANDARD = set("ACDEFGHIKLMNPQRSTVWY")
COLUMNS = ["File", "Strain_Labels_In_Headers", "Proteins", "Total_Residues",
           "Min_Length", "Max_Length", "Nonstandard_Residues", "MAG_Annotated_Proteins",
           "Proteins_In_Orthogroups", "Proteins_Not_In_Orthogroups", "SHA256"]


def orthogroup_members(path: Path) -> dict[str, set[str]]:
    """Return {proteome column: accessions assigned to any orthogroup}."""
    rows = u.read_tsv(path, ["Orthogroup"])
    if not rows:
        raise u.PipelineError(f"No orthogroups in {path}")
    members = {name: set() for name in rows[0] if name != "Orthogroup"}
    for row in rows:
        for name, cell in row.items():
            if name == "Orthogroup":
                continue
            for accession in filter(None, (x.strip() for x in cell.split(","))):
                if accession in members[name]:
                    raise u.PipelineError(f"{accession} occurs in two orthogroups ({name})")
                members[name].add(accession)
    return members


def validate(proteome_dir: Path, orthogroups: Path) -> list[dict]:
    """Validate every proteome and return one manifest row per file."""
    members = orthogroup_members(orthogroups)
    files = u.proteome_files(proteome_dir)
    if set(members) != {f.stem for f in files}:
        raise u.PipelineError("Orthogroups.tsv columns do not match the proteome file names")
    owner: dict[str, str] = {}
    digests: dict[str, str] = {}
    manifest = []
    for path in files:
        records = u.read_fasta(path)
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest in digests:
            raise u.PipelineError(f"{path.name} is byte-identical to {digests[digest]}")
        digests[digest] = path.name
        for record in records:
            if record.token in owner:
                raise u.PipelineError(
                    f"Accession {record.token} appears in {owner[record.token]} and {path.name}")
            owner[record.token] = path.name
        accessions = {r.token for r in records}
        unknown = members[path.stem] - accessions
        if unknown:
            raise u.PipelineError(
                f"{len(unknown)} accession(s) in Orthogroups.tsv are absent from "
                f"{path.name}, e.g. {sorted(unknown)[0]}")
        lengths = [len(r.sequence.rstrip("*")) for r in records]
        manifest.append({
            "File": path.name,
            "Strain_Labels_In_Headers": "; ".join(sorted({u.organism_label(r.header) or "none"
                                                          for r in records})),
            "Proteins": len(records),
            "Total_Residues": sum(lengths),
            "Min_Length": min(lengths),
            "Max_Length": max(lengths),
            "Nonstandard_Residues": sum(c not in STANDARD for r in records
                                        for c in r.sequence.rstrip("*")),
            "MAG_Annotated_Proteins": sum("MAG:" in r.header for r in records),
            "Proteins_In_Orthogroups": len(members[path.stem]),
            "Proteins_Not_In_Orthogroups": len(accessions - members[path.stem]),
            "SHA256": digest,
        })
    return manifest


def main() -> None:
    """Command-line entry point."""
    root = u.make_parser(__doc__).parse_args().root
    manifest = validate(root / "data/raw/proteomes", root / "data/raw/orthofinder/Orthogroups.tsv")
    u.write_tsv(root / "data/metadata/proteome_manifest.tsv", COLUMNS, manifest)
    u.log.info("Validated %d proteomes, %d proteins", len(manifest),
               sum(r["Proteins"] for r in manifest))


if __name__ == "__main__":
    u.run_cli(main)
