# Results

## Findings that affect interpretation

1. **Kato PP proteins were missed in the historical human summary.** Their FASTA
   IDs contain a space (`OG...|Kato PP|...`), BLAST reports them cut at the space,
   and the historical script looked up the full header. All 53 Kato PP proteins
   were recorded with zero human hits. Your earlier recreation and this pipeline
   resolve them. Orthogroup flags are unchanged (22 flagged, 31 not), but hit
   counts change. A test shows that removing the Kato hits and using historical
   ranking restores both historical human tables.
2. **32 versus 31.** `Step4_32_No_Human_Hit_OGs.txt` equals the result of a
   best-hit-only rule (inferred; its generating code was not supplied). OG0000453
   has secondary hits passing the thresholds although its best hits do not, so the
   any-hit rule excludes it. The historical 31 list matches this pipeline. The
   name "No_Human_Hit" is misleading: several of these orthogroups have hits below
   threshold.
3. **The human search was not restricted to reviewed proteins.** Of 8,532 hits,
   854 are `sp|` and 7,678 are `tr|`. Considering only the `sp|` hits gives 32
   (OG0000453 passes). This is a filter on existing results, not a new search
   against a reviewed-only database, which could differ.
4. **Best-hit tie-breaking** differs between the historical and documented rules
   (218 differing cells in the best-hit table, mostly equal-bit-score
   alternatives). The 31 final orthogroups are identical under both.

## Comparison with earlier outputs (default run)

All your earlier `_recreated` files are reproduced (see
`results/comparison/Comparison_Report.tsv`). The earlier final candidate table
differs because it was built from the historical summaries; the new one uses the
recreated ones. With `--tie-break historical`, all compared DEG files match the
historical ones; human differences are due to finding 1, and the 32-list
difference to finding 2.

## Final candidates (default run)

| Orthogroup | DEG best-hit gene | DEG best-hit function | Mean DEG identity (%) | Human hits below threshold (proteins of 20) |
|---|---|---|---|---|
| OG0000307 | - | dTMP kinase | 37.4027 | 0 |
| OG0000310 | engA | GTP-binding protein EngA | 40.257 | 0 |
| OG0000320 | - | N5-glutamine S-adenosyl-L-methionine-dependent methyltransferase | 31.285 | 19 |
| OG0000321 | truA | tRNA pseudouridine synthase A | 32.3785 | 20 |
| OG0000325 | - | chromosome segregation ATPase | 50.9248 | 0 |
| OG0000326 | gidB | methyltransferase GidB | 33.2587 | 0 |
| OG0000327 | - | preprotein translocase subunit TatC | 38.756 | 0 |
| OG0000340 | radA | DNA repair protein RadA | 42.5577 | 0 |
| OG0000341 | yhhF/rsmD | Putative methylase yhhF (EC 2.1.1.-) | 31.172 | 0 |
| OG0000342 | fabZ | (3R)-hydroxymyristoyl-ACP dehydratase | 40.8845 | 0 |
| OG0000344 | xerD | site-specific tyrosine recombinase XerD | 34.4656 | 0 |
| OG0000346 | - | SsrA-binding protein | 52.4137 | 0 |
| OG0000348 | - | hypothetical protein | 32.3033 | 20 |
| OG0000358 | - | zinc metalloprotease | 32.2216 | 0 |
| OG0000368 | - | ribosome-recycling factor | 48.6324 | 0 |
| OG0000394 | uvrA | exinuclease ABC subunit A | 50.5335 | 20 |
| OG0000404 | - | CDP-diacylglycerol--serine O-phosphatidyltransferase | 38.3476 | 0 |
| OG0000405 | - | phosphatidylserine decarboxylase proenzyme | 55.1156 | 0 |
| OG0000408 | lysK | lysyl-tRNA synthetase | 49.9612 | 0 |
| OG0000418 | - | site-specific tyrosine recombinase | 37.743 | 0 |
| OG0000419 | - | DnaK suppressor protein | 50.0 | 0 |
| OG0000428 | ptrBb | Probable protease II PtrBb [second part] (oligopeptidase B) | 36.2739 | 20 |
| OG0000429 | rpsT | 30S ribosomal protein S20 | 43.678 | 0 |
| OG0000430 | - | 50S ribosomal protein L17 | 64.286 | 20 |
| OG0000431 | rpoA | DNA-directed RNA polymerase alpha subunit | 55.0726 | 0 |
| OG0000435 | - | preprotein translocase subunit SecY | 51.2371 | 0 |
| OG0000450 | murF | UDP-MurNAc-pentapeptide synthetase | 31.5557 | 0 |
| OG0000451 | - | UDP-N-acetylmuramoyl-L-alanyl-D-glutamate--2, 6-diaminopimelate ligase | 33.8628 | 0 |
| OG0000462 | - | protein translocase subunit SecF | 37.8578 | 0 |
| OG0000464 | - | preprotein translocase subunit SecA | 49.2486 | 0 |
| OG0000467 | - | hypothetical protein | 53.0787 | 0 |

25 of the 31 have no reported human hit in this search; 6 have hits that do not
meet all thresholds: OG0000320, OG0000321, OG0000348, OG0000394, OG0000428 and
OG0000430. Check these carefully. For example, the best human hit of OG0000430
(MRPL17) has identity above 30 % with query coverage just under 70 %, and that of
OG0000321 (PUSL1) has high coverage with identity just under 30 %.

Gene names and functions are those of the best DEG hit, not curated annotation of
the *Orientia* protein; `-` and "hypothetical protein" are as supplied. Compare
with `Single_Copy_Core_Orthogroup_Master.tsv` before drawing conclusions.
