# Identification and Prioritization of Potential Drug Targets in *Orientia tsutsugamushi*

Comparative orthology, essentiality evidence and human homology screening across
20 *O. tsutsugamushi* proteomes.

> Computational screening only. The candidates are hypotheses; none has been
> experimentally validated as essential or druggable.

## Result summary

| Step | Count |
|---|---|
| Proteomes / proteins | 20 / 41,528 |
| Orthogroups (OrthoFinder) | 4,393 |
| Core orthogroups, 90 / 95 / 100 % | 505 / 346 / 140 |
| Single-copy core orthogroups (proteins) | 87 (1,740) |
| DEG hits: input / passing thresholds | 19,720 / 13,800 |
| Orthogroups with a DEG hit / in all 20 proteomes | 61 / 53 |
| Excluded for strong human homology | 22 |
| **Final candidate orthogroups (proteins)** | **31 (620)** |

The 31 is the result under the *any human hit* rule applied to all supplied human
hits. Under a reviewed-only (`sp|`) or best-hit-only rule it is 32 (adds
OG0000453). See [docs/RESULTS.md](docs/RESULTS.md).

## Quick start (Ubuntu / WSL)

    sudo apt update && sudo apt install -y python3 python3-venv python3-pip unzip
    unzip Orientia_Drug_Target_Identification_reconstructed.zip -d ~/projects
    cd ~/projects/Orientia_Drug_Target_Identification
    python3 -m venv .venv
    source .venv/bin/activate
    pip install -r requirements.txt
    python scripts/run_pipeline.py      # complete pipeline
    python -m pytest -v                 # tests

Without openpyxl: `python3 scripts/run_pipeline.py --skip-excel`.
Conda alternative: `conda env create -f environment.yml && conda activate orientia-targets`.

## VS Code

1. Install VS Code on Windows and its **WSL** extension.
2. In the Ubuntu terminal, inside the project folder, run `code .`
3. Accept the recommended extensions.
4. `Ctrl+Shift+P`, then *Python: Select Interpreter*, and choose `.venv/bin/python`.
5. Press `F5` with *Run complete pipeline* selected, or use the Testing panel.

## Running individual stages (in this order)

| Command (`python scripts/...`) | Task |
|---|---|
| `quality_control/verify_original_files.py` | check preserved files |
| `quality_control/01_validate_proteomes.py` | validate 20 proteomes |
| `orthology/02_summarize_orthofinder.py` | orthology and core summaries |
| `orthology/03_build_single_copy_core.py` | single-copy core dataset |
| `essentiality/04_filter_deg_hits.py` | filter DEG hits |
| `essentiality/05_select_best_deg_hit.py` | annotate, best hit per query |
| `essentiality/06_summarize_essentiality.py` | orthogroup summary, 53 candidates |
| `human_homology/07_screen_human_homology.py` | human screen and sensitivity |
| `integration/08_integrate_final_candidates.py` | final table and FASTA |
| `integration/09_export_excel.py` | Excel workbook |
| `quality_control/10_compare_with_historical.py` | compare with earlier results |

Every script accepts `--help`. Stages 5-7 accept `--tie-break historical`; use the
same value for all three (`run_pipeline.py --tie-break historical` does this).

## Layout

    data/raw/                  supplied proteomes, OrthoFinder tables, raw BLASTP tables
    data/metadata/             checksums of originals, proteome manifest
    data/processed/            derived DEG annotation lookup
    results/<stage>/historical/           original research outputs (unchanged)
    results/<stage>/previous_recreation/  outputs of your earlier recreation (unchanged)
    results/<stage>/recreated/            outputs written by this pipeline
    results/comparison/        differences between the three
    scripts/  tests/  docs/  databases/  legacy/

Not reproduced from scratch: OrthoFinder and the BLASTP searches (databases and
run parameters were not supplied). See [docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md).

No licence has been chosen; add one and your name in `CITATION.cff` before publishing.
