# Reproducibility

    python scripts/run_pipeline.py
    python -m pytest -v

* Reproduced from saved inputs: validation, orthology summaries, core dataset,
  filtering, best hits, summaries, human screen, integration.
* Not reproduced: OrthoFinder, BLASTP searches, DEG annotation (recovered from
  the historical annotated table, so that table's annotation columns are not
  independently verified).
* TSV and FASTA outputs are deterministic. The `.xlsx` file embeds timestamps, so
  its bytes change between runs.
* Each run overwrites `recreated/` and `results/comparison/`. The shipped copies
  come from the default (documented) tie-break.
* Numeric comparison tolerance: 1.01e-4 absolute for values of magnitude 1 or
  more (historical means have 4 decimals); otherwise relative 1e-9.

To record your environment: `python --version; pip freeze`.
