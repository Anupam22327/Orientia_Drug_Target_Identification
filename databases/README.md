# Reference databases

No database files were included in the supplied project (its reference-database
folder was empty). The pipeline starts from the saved BLASTP tables in
`data/raw/blast/`, so it runs without them.

| Resource | Used for | What the supplied files show | Not recorded |
|---|---|---|---|
| DEG (Database of Essential Genes) | essentiality evidence | subject IDs of the form `DEG10xxxxxx` | release, download date, subset, BLAST+ version and command |
| Human protein set (UniProt format) | human homology | `sp|` (reviewed) and `tr|` (unreviewed) subjects, `OS=Homo sapiens OX=9606` | release, download date, BLAST+ version and command |

## Re-running searches (optional)

Download the protein FASTA files yourself from the DEG and UniProt websites,
record the release and date, and place them here (they are ignored by Git).

    sudo apt install ncbi-blast+
    python scripts/blast/run_blastp.py --target deg   --database databases/deg.faa   --output databases/new_deg.tsv
    python scripts/blast/run_blastp.py --target human --database databases/human_reviewed.faa --output databases/new_human.tsv

For a reviewed-only human screen, download only reviewed (Swiss-Prot) entries.
New results will not necessarily equal the historical ones.
`run_blastp.py` has not been run against real BLAST+ (it was unavailable when
this project was rebuilt); only its command construction and `--help` are tested.
