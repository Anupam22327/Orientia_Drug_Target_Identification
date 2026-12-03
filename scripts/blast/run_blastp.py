#!/usr/bin/env python3
"""Re-run a BLASTP search from the candidate FASTA (optional; needs NCBI BLAST+).

Produces the column layout the pipeline reads. The database FASTA must be
obtained by you (see databases/README.md). The BLAST+ version, database release
and parameters of the historical searches were not recorded, so a new search is
NOT expected to reproduce the historical tables exactly. Never point --output at
data/raw/.

Usage:
  python scripts/blast/run_blastp.py --target deg   --database databases/deg.faa   --output databases/new_deg.tsv
  python scripts/blast/run_blastp.py --target human --database databases/human.faa --output databases/new_human.tsv
"""
from __future__ import annotations

import shutil
import subprocess
import tempfile
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import orientia_utils as u  # noqa: E402

def commands(query: Path, database: Path, db_prefix: Path, output: Path, target: str,
             evalue: float, threads: int, max_targets: int) -> list[list[str]]:
    """Build the makeblastdb and blastp command lines."""
    fields = "qseqid sseqid pident length qlen slen qcovs evalue bitscore"
    if target == "human":
        fields += " stitle"
    return [
        ["makeblastdb", "-in", str(database), "-dbtype", "prot", "-out", str(db_prefix)],
        ["blastp", "-query", str(query), "-db", str(db_prefix), "-out", str(output),
         "-evalue", str(evalue), "-num_threads", str(threads),
         "-max_target_seqs", str(max_targets), "-outfmt", f"6 {fields}"],
    ]


def main() -> None:
    """Command-line entry point."""
    parser = u.make_parser(__doc__)
    parser.add_argument("--target", choices=["deg", "human"], required=True)
    parser.add_argument("--database", type=Path, required=True, help="protein FASTA database")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--query", type=Path, help="default: stage 3 core FASTA (deg) or candidates (human)")
    parser.add_argument("--evalue", type=float, default=u.MAX_EVALUE)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--max-target-seqs", type=int, default=500)
    args = parser.parse_args()
    default = ("results/orthology/recreated/Single_Copy_Core_Proteins_87_OGs.faa"
               if args.target == "deg" else "results/essentiality/recreated/DEG_Candidate_Proteins.faa")
    query = args.query or args.root / default
    u.index_by_token(u.read_fasta(query))
    u.require_file(args.database)
    output = args.output.resolve()
    if (args.root / "data/raw").resolve() in output.parents or output.exists():
        raise u.PipelineError(f"Refusing to overwrite or write into raw data: {output}")
    for program in ("makeblastdb", "blastp"):
        if shutil.which(program) is None:
            raise u.PipelineError(f"{program} not found. Install BLAST+: sudo apt install ncbi-blast+")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as work:
        for command in commands(query, args.database, Path(work) / "db", output, args.target,
                                args.evalue, args.threads, args.max_target_seqs):
            u.log.info("Running: %s", " ".join(command))
            result = subprocess.run(command)
            if result.returncode != 0:
                raise u.PipelineError(f"{command[0]} failed with exit code {result.returncode}")
    u.log.info("BLASTP results written to %s", output)


if __name__ == "__main__":
    u.run_cli(main)
