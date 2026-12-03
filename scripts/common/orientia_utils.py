"""Shared helpers for the Orientia drug-target screening pipeline.

Provides project-root resolution, logging, FASTA parsing, protein identifier
handling, validated TSV/BLASTP input and tab-separated output. Standard library
only. This module is imported by the numbered scripts; it is not run directly.
"""
from __future__ import annotations

import argparse
import csv
import logging
import math
import sys
from collections import Counter
from pathlib import Path
from typing import Callable, Iterable, Iterator, NamedTuple, Sequence

PROJECT_ROOT = Path(__file__).resolve().parents[2]
EXPECTED_PROTEOMES = 20

# Research criteria taken from the original scripts. Do not edit silently.
MIN_IDENTITY = 30.0
MIN_COVERAGE = 70.0
MAX_EVALUE = 1e-5

BLAST_COLUMNS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen",
                 "qcovs", "evalue", "bitscore"]
ANNOTATED_COLUMNS = ["Orientia_Protein", "DEG_ID", "Identity", "Alignment_Length",
                     "Query_Length", "DEG_Length", "Query_Coverage", "Evalue",
                     "Bit_Score", "Gene_Name", "COG", "Class", "Function", "Organism"]

log = logging.getLogger("orientia")


class PipelineError(Exception):
    """An input or consistency problem that the user can act on."""


class FastaRecord(NamedTuple):
    """One FASTA entry; ``header`` excludes the leading '>'."""

    header: str
    sequence: str

    @property
    def token(self) -> str:
        """First whitespace-delimited word: the identifier BLAST reports."""
        return self.header.split()[0]


# ---------------------------------------------------------------- command line
def make_parser(description: str) -> argparse.ArgumentParser:
    """Create a parser carrying the options shared by all scripts."""
    parser = argparse.ArgumentParser(
        description=description, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", type=Path, default=PROJECT_ROOT,
                        help="project root (default: located from this script)")
    return parser


def run_cli(main: Callable[[], None]) -> None:
    """Run ``main`` with logging, turning expected failures into clear messages."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    try:
        main()
    except (PipelineError, OSError, UnicodeDecodeError) as error:
        log.error("%s", error)
        sys.exit(1)


# ----------------------------------------------------------------------- files
def require_file(path: Path) -> Path:
    """Return ``path`` if it is a non-empty file, otherwise raise."""
    if not path.is_file():
        raise PipelineError(f"Input file not found: {path}")
    if path.stat().st_size == 0:
        raise PipelineError(f"Input file is empty: {path}")
    return path


def read_fasta(path: Path) -> list[FastaRecord]:
    """Parse a protein FASTA file, rejecting malformed or duplicate records."""
    require_file(path)
    records: list[FastaRecord] = []
    seen: set[str] = set()
    header: str | None = None
    chunks: list[str] = []

    def flush() -> None:
        if header is None:
            return
        sequence = "".join(chunks).upper()
        if not sequence:
            raise PipelineError(f"{path.name}: record '{header}' has no sequence")
        if not sequence.rstrip("*").isalpha():
            raise PipelineError(f"{path.name}: invalid characters in '{header}'")
        records.append(FastaRecord(header, sequence))

    with path.open(encoding="utf-8-sig") as handle:
        for number, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header, chunks = line[1:].strip(), []
                if not header:
                    raise PipelineError(f"{path.name}:{number}: empty FASTA header")
                if header in seen:
                    raise PipelineError(f"{path.name}:{number}: duplicate header '{header}'")
                seen.add(header)
            elif header is None:
                raise PipelineError(f"{path.name}:{number}: sequence before first header")
            else:
                chunks.append(line)
    flush()
    if not records:
        raise PipelineError(f"No FASTA records in {path}")
    return records


def write_fasta(path: Path, records: Iterable[FastaRecord], width: int = 0) -> int:
    """Write records; ``width`` 0 keeps each sequence on one line."""
    path.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            step = width or len(record.sequence)
            for start in range(0, len(record.sequence), step):
                handle.write(record.sequence[start:start + step] + "\n")
            count += 1
    log.info("Wrote %d sequences to %s", count, path)
    return count


def read_tsv(path: Path, required: Sequence[str] = ()) -> list[dict[str, str]]:
    """Read a headed TSV and validate its columns and row widths."""
    require_file(path)
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        missing = [c for c in required if c not in columns]
        if missing:
            raise PipelineError(f"{path.name}: missing column(s): {', '.join(missing)}")
        rows = []
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise PipelineError(f"{path.name}:{reader.line_num}: wrong number of columns")
            rows.append(row)
    return rows


def write_tsv(path: Path, columns: Sequence[str], rows: Iterable[dict]) -> int:
    """Write a headed TSV with Unix line endings and a fixed column order."""
    path.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
            count += 1
    log.info("Wrote %d rows to %s", count, path)
    return count


def read_blast(path: Path, with_title: bool = False) -> Iterator[list[str]]:
    """Yield validated rows of headerless tabular BLASTP output.

    Columns follow ``BLAST_COLUMNS``, plus ``stitle`` when ``with_title``.
    Values are returned as the original strings so numbers are not reformatted.
    """
    require_file(path)
    expected = len(BLAST_COLUMNS) + (1 if with_title else 0)
    with path.open(encoding="utf-8") as handle:
        for number, raw in enumerate(handle, 1):
            line = raw.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) != expected:
                raise PipelineError(
                    f"{path.name}:{number}: expected {expected} columns, found {len(fields)}")
            try:
                pident, qcov, evalue, bits = (float(fields[i]) for i in (2, 6, 7, 8))
            except ValueError as error:
                raise PipelineError(f"{path.name}:{number}: non-numeric value ({error})") from error
            if not all(math.isfinite(v) for v in (pident, qcov, evalue, bits)):
                raise PipelineError(f"{path.name}:{number}: non-finite value")
            if not (0 <= pident <= 100 and 0 <= qcov <= 100 and evalue >= 0 and bits >= 0):
                raise PipelineError(f"{path.name}:{number}: value out of range")
            yield fields


def passes_thresholds(identity: float, coverage: float, evalue: float) -> bool:
    """Apply identity >= 30 %, query coverage >= 70 % and E-value <= 1e-5."""
    return identity >= MIN_IDENTITY and coverage >= MIN_COVERAGE and evalue <= MAX_EVALUE


# ----------------------------------------------------------------- identifiers
def orthogroup_of(identifier: str) -> str:
    """Return the orthogroup from ``OG|strain|accession`` (or its BLAST token)."""
    parts = identifier.split("|")
    if len(parts) < 2 or not (parts[0].startswith("OG") and parts[0][2:].isdigit()):
        raise PipelineError(f"Unexpected protein identifier: '{identifier}'")
    return parts[0]


def strain_of(identifier: str) -> str:
    """Return the strain/source field of a pipeline protein identifier."""
    orthogroup_of(identifier)
    strain = identifier.split("|")[1]
    if not strain:
        raise PipelineError(f"Identifier lacks a strain field: '{identifier}'")
    return strain


def accession_of(header: str) -> str:
    """Return the protein accession (last field) of a full pipeline header."""
    parts = header.split("|")
    if len(parts) != 3 or not parts[2].strip():
        raise PipelineError(f"Expected 'orthogroup|strain|accession', got '{header}'")
    return parts[2].split()[0]


def subject_accession(subject: str) -> str:
    """Extract the accession from a UniProt ``db|ACC|NAME`` subject identifier."""
    parts = subject.split("|")
    return parts[1] if len(parts) >= 3 and parts[1] else subject


def index_by_token(records: Iterable[FastaRecord]) -> dict[str, FastaRecord]:
    """Map BLAST query tokens to FASTA records.

    BLAST truncates identifiers at whitespace, so ``OG1|Kato PP|X`` is reported
    as ``OG1|Kato``. This map restores the full record and refuses ambiguity.
    """
    index: dict[str, FastaRecord] = {}
    for record in records:
        if record.token in index:
            raise PipelineError(
                f"Identifiers '{index[record.token].header}' and '{record.header}' "
                f"both truncate to '{record.token}' and cannot be told apart in BLAST output")
        index[record.token] = record
    return index


# --------------------------------------------------------------- proteome data
def proteome_files(directory: Path, expected: int = EXPECTED_PROTEOMES) -> list[Path]:
    """Return ``<number>protein.faa`` files in lexical order, checking the count."""
    files = sorted(p for p in directory.glob("*protein.faa")
                   if p.name[:-len("protein.faa")].isdigit())
    if len(files) != expected:
        raise PipelineError(f"Expected {expected} proteome files in {directory}, found {len(files)}")
    return files


def organism_label(header: str) -> str:
    """Return the text inside the final balanced [...] of an NCBI-style header."""
    if not header.endswith("]"):
        return ""
    depth = 0
    for position in range(len(header) - 1, -1, -1):
        depth += {"]": 1, "[": -1}.get(header[position], 0)
        if depth == 0:
            return header[position + 1:-1]
    return ""


def strain_label(header: str, filename: str) -> str:
    """Strain named in the header (``str. X``), else the source file name."""
    label = organism_label(header)
    return label.split("str.", 1)[1].strip() if "str." in label else filename


def description_of(header: str) -> str:
    """Return the annotation text following the accession."""
    parts = header.split(maxsplit=1)
    return parts[1] if len(parts) > 1 else "No annotation"


def most_common(values: Sequence[str]) -> str:
    """Most frequent value; ties resolve to the first one encountered."""
    return Counter(values).most_common(1)[0][0]
