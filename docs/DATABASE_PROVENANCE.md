# Database and file provenance

Only facts visible in the supplied files are listed.

| Input | Evidence available | Missing (please record if you can) |
|---|---|---|
| 20 proteomes `N protein.faa` | NCBI-style accessions and organism text in headers | assembly accessions, download date, strain identity of files without `str.` |
| OrthoFinder tables | file contents; an original script names a `Results_Nov04` folder and writes "OrthoFinder v3.2" in a workbook | command line, log, species tree, unassigned-genes table |
| DEG BLASTP table | 19,720 headerless rows | DEG release, BLAST+ version, command |
| DEG annotation | only as columns of `DEG_BLASTP_annotated.tsv` | original DEG annotation file |
| Human BLASTP table | 8,532 rows with UniProt-style subjects and titles | UniProt release, BLAST+ version, command |

The file naming in headers (file number to strain) is listed per file in
`data/metadata/proteome_manifest.tsv`. Files 1-7 name Kato PP, Gilliam, TA763,
UT76, TA716, Sido and UT144; files 8-20 give no strain name.

`data/metadata/original_file_manifest.tsv` maps every supplied file to its new
location with its SHA-256 checksum.
