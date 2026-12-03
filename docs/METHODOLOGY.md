# Methodology

Thresholds (from the original scripts, unchanged): identity >= 30 %, query
coverage >= 70 %, E-value <= 1e-5. Bounds are inclusive.

1. **Proteome validation.** 20 FASTA files; duplicates, non-standard residues and
   agreement with OrthoFinder membership are checked.
2. **Orthology.** Supplied OrthoFinder tables are summarised. Core 90/95/100 % =
   present in at least 18/19/20 proteomes.
3. **Single-copy core.** Exactly one protein in each of 20 proteomes; checked
   against OrthoFinder's single-copy list. Representative name = most common
   cleaned annotation (first encountered on ties).
4. **DEG filtering.** Thresholds applied to the saved BLASTP table.
5. **Best DEG hit.** Default: bit score, E-value, identity, coverage, DEG ID.
   `historical`: bit score, then lowest DEG ID (inferred from the old output; it
   reproduces it exactly, but the original code was not supplied).
6. **Orthogroup evidence.** Means are over the best hit of each protein with a
   hit. Candidates have hits in all 20 proteomes (rule reconstructed: it selects
   exactly the historical 53). In `historical` mode the orthogroup best hit is
   the first highest-scoring row and mean coverage keeps 4 decimals.
7. **Human screen.** All saved hits of the 53 x 20 proteins.
8. **Homolog flag.** A protein is flagged if any hit passes all thresholds; an
   orthogroup is flagged if any protein is. The "best human hit" columns show the
   top-scoring hit, which need not be the hit that triggered the flag.
9. **Integration.** 53 candidates minus flagged orthogroups.
10. **Outputs.** Table, FASTA, exclusions, Excel workbook.

"Prioritized" here means filtered by these criteria. No score or rank order is
computed; the final table is sorted by orthogroup ID.
