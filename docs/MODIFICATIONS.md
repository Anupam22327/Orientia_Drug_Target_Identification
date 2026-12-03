# Summary of modifications

* All 65 supplied files kept byte for byte (checksum verified), moved to the new
  layout. Empty original folders were not recreated.
* Original scripts moved to `legacy/original_scripts/`; all tasks rewritten in
  `scripts/` with project-root resolution, validation, logging and `--help`.
* Added: shared library, proteome validation, pipeline runner, comparison and
  checksum scripts, human-screen sensitivity table, optional BLASTP runner.
* Candidate selection (53 and 31) is now computed instead of read from a saved list.
* Fixed in the rewrite: BLAST identifiers truncated at spaces are resolved; scripts
  no longer depend on personal paths or the working directory.
* Output differences from earlier files: LF line endings; the human protein
  summary has two extra columns (`Protein_Accession`, `Strong_Hit_Count`); the
  final table has four extra columns; the exclusion list has two extra columns and
  covers all 22 flagged orthogroups (previously 1, relative to the 32 list);
  candidate gene/protein files have no "53" in their names.
* Excel export is one new workbook, not a copy of the two earlier layouts.
* Thresholds unchanged.
* Added tests, VS Code settings, documentation, environment files.
