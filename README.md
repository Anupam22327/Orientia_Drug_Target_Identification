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
# Identification and Prioritization of Potential Drug Targets in *Orientia tsutsugamushi*

**A Comparative Genomics and Bioinformatics Approach**

![Research](https://img.shields.io/badge/Research-Computational%20Bioinformatics-blue)
![Analysis](https://img.shields.io/badge/Analysis-Comparative%20Genomics-green)
![Language](https://img.shields.io/badge/Language-Python-yellow)
![Platform](https://img.shields.io/badge/Platform-Linux%20%7C%20WSL-lightgrey)
![Status](https://img.shields.io/badge/Status-Computational%20Analysis-orange)

## 1. Project Overview

Scrub typhus is an infectious disease caused by the obligate intracellular bacterium *Orientia tsutsugamushi*. Identification of conserved and potentially essential bacterial proteins can provide useful starting points for investigating novel therapeutic targets.

This project applies a comparative genomics-based bioinformatics approach to identify and prioritize potential drug targets in *Orientia tsutsugamushi* using protein sequence analysis, orthology identification, essentiality evidence and human homology screening.

Protein sequences from 20 *Orientia tsutsugamushi* strains were analysed to identify conserved orthogroups. Candidate proteins were subsequently compared against the Database of Essential Genes (DEG) to identify similarity to known essential proteins. Human homology screening was performed using a reviewed human protein reference database to assess potential similarity to host proteins.

The results from these analyses were integrated to generate a prioritized list of candidate orthogroups for further investigation.

**This is a computational target-identification and prioritization study. The shortlisted candidates are not experimentally validated drug targets.**

## 2. Research Objectives

The major objectives of this project are:

- Analyse protein sequences from 20 *Orientia tsutsugamushi* strains.
- Identify orthologous protein groups using OrthoFinder.
- Identify core and single-copy core orthogroups.
- Screen candidate proteins against the Database of Essential Genes.
- Identify potential essentiality evidence using BLASTP similarity.
- Assess similarity between bacterial proteins and the human reviewed proteome.
- Integrate comparative genomics, essentiality and human homology evidence.
- Generate a prioritized list of potential drug-target candidates.

## 3. Computational Workflow

The project follows a multi-stage bioinformatics workflow.

```text
20 Orientia tsutsugamushi Strain Proteomes
                    |
                    v
          Protein FASTA Validation
                    |
                    v
               OrthoFinder
                    |
                    v
           Orthogroup Identification
                    |
                    v
        Core Orthogroup Identification
                    |
                    v
       Single-Copy Core Protein Analysis
                    |
                    v
             DEG BLASTP Screening
                    |
                    v
          Essentiality-Based Filtering
                    |
                    v
           Best-Hit Identification
                    |
                    v
       Orthogroup-Level Essentiality Summary
                    |
                    v
          Human Proteome BLASTP
                    |
                    v
           Human Homology Assessment
                    |
                    v
           Evidence Integration
                    |
                    v
       Prioritized Candidate Orthogroups
                    |
                    v
         Final Candidate Protein FASTA
```

## 4. Tools and Technologies

| Tool / Resource | Application |
|---|---|
| OrthoFinder | Orthogroup identification and comparative genomics |
| BLASTP | Protein sequence similarity searching |
| Database of Essential Genes (DEG) | Essentiality reference evidence |
| UniProt reviewed human proteome | Human protein homology screening |
| Python | Analysis automation and data processing |
| Biopython | Protein FASTA parsing and sequence handling |
| Pandas | Tabular data processing and integration |
| Linux / Ubuntu / WSL | Bioinformatics command-line environment |
| Visual Studio Code | Code development and project management |
| Git and GitHub | Version control and project publication |

## 5. Methodology

### 5.1. Proteome Collection and Validation

Protein FASTA datasets from 20 *Orientia tsutsugamushi* strains were used as the primary input.

The proteomes were organized for comparative analysis and checked for FASTA readability and valid protein records.

### 5.2. Orthology Analysis Using OrthoFinder

OrthoFinder was used to identify orthogroups across the 20 strain proteomes.

An orthogroup represents a group of genes or proteins descended from a common ancestral gene.

Orthogroup distribution was analysed to identify proteins conserved across multiple strains.

The analysis identified:

- 4,393 total orthogroups.
- 505 orthogroups present in at least 18 of 20 strains.
- 346 orthogroups present in at least 19 of 20 strains.
- 140 orthogroups present in all 20 strains.
- 87 single-copy core orthogroups.

Single-copy core orthogroups represent protein groups with one corresponding protein in every analysed strain under the applied criteria.

### 5.3. DEG-Based Essentiality Screening

Candidate protein sequences were compared against the Database of Essential Genes (DEG) using BLASTP.

The purpose was to identify *Orientia* proteins with sequence similarity to proteins reported as essential in reference organisms.

The following filtering thresholds were applied:

| Parameter | Threshold |
|---|---:|
| Percentage identity | ≥30% |
| Query coverage | ≥70% |
| E-value | ≤1e-5 |

The initial DEG BLASTP dataset contained 19,720 records.

After filtering, 13,800 qualifying records were retained.

#### Best-Hit Selection

When multiple DEG proteins matched the same *Orientia* protein, the best qualifying hit was selected using a deterministic ranking procedure:

1. Highest bit score.
2. Lowest E-value.
3. Highest percentage identity.
4. Highest query coverage.
5. Alphabetical DEG identifier.

The filtered dataset contained 1,165 unique *Orientia* protein queries.

#### Orthogroup-Level Summary

The DEG evidence was summarized at the orthogroup level to connect individual protein matches with conserved protein groups.

The historical essentiality summary contained 61 orthogroups.

### 5.4. Human Homology Screening

Candidate bacterial proteins were compared against a reviewed human protein reference database using BLASTP.

The objective was to identify candidate proteins with qualifying sequence similarity to human proteins.

The following thresholds were applied:

| Parameter | Threshold |
|---|---:|
| Percentage identity | ≥30% |
| Query coverage | ≥70% |
| E-value | ≤1e-5 |

Proteins without qualifying human similarity hits under these criteria were considered for further prioritization.

The absence of a qualifying hit does not establish complete absence of human homology or guarantee host safety.

### 5.5. Evidence Integration and Candidate Prioritization

The essentiality and human homology evidence were integrated using the documented historical orthogroup summaries and candidate classification.

The historical candidate list contained 32 orthogroups:

- 31 classified as `NO_STRONG_HIT`.
- 1 classified as `FLAGGED`.

Orthogroup OG0000453, associated with human EARS2 similarity, was excluded from the final prioritized set.

The resulting historical integrated candidate set contained:

- 31 prioritized orthogroups.
- 620 protein sequences.
- One sequence per retained orthogroup from each of the 20 strains.

Calculation:

```text
31 orthogroups × 20 strains = 620 protein sequences
```

These represent computationally prioritized candidates for future investigation.

## 6. Key Results

| Analysis | Result |
|---|---:|
| Number of *Orientia* strains | 20 |
| Total orthogroups | 4,393 |
| Orthogroups present in all 20 strains | 140 |
| Single-copy core orthogroups | 87 |
| DEG candidate genes/proteins | 53 |
| Raw DEG BLASTP records | 19,720 |
| Filtered DEG records | 13,800 |
| Unique Orientia protein queries in filtered DEG results | 1,165 |
| Historical essentiality summary | 61 orthogroups |
| Historical candidate list | 32 orthogroups |
| Excluded flagged orthogroups | 1 |
| Final prioritized orthogroups | 31 |
| Final candidate protein sequences | 620 |

## 7. Reproducibility and Quality Control

Reproducibility checks were performed by recreating selected historical analysis outputs and comparing them against the original files.

### DEG Filtering Verification

| Verification | Result |
|---|---:|
| Historical filtered records | 13,800 |
| Recreated filtered records | 13,800 |
| Missing records | 0 |
| Additional records | 0 |
| Exact ordered match | True |

### Best-Hit Verification

The historical best-hit output contained 1,165 unique queries.

All selected historical hits had maximum bit scores. However, 73 tie selections could not be reproduced exactly because the historical tie-breaking procedure was not documented.

A deterministic ranking procedure was implemented for future reproducibility.

### Orthogroup Essentiality Summary Verification

| Verification | Result |
|---|---:|
| Historical orthogroups | 61 |
| Recreated orthogroups | 61 |
| Missing orthogroups | 0 |
| Additional orthogroups | 0 |
| Orthogroups with differences | 35 |

Differences were associated with formatting, numerical precision and best-hit selection differences.

Historical and recreated outputs are retained separately to preserve provenance.

## 8. Project Structure

The repository separates input data, reference resources, scripts, analysis outputs, tests and documentation.

```text
Orientia_Drug_Target_Identification/
│
├── 01_Input_Data/
│   └── 20_strain_proteomes/
│
├── 02_Reference_Databases/
│   ├── DEG/
│   └── Human_Reviewed_Proteome/
│
├── 03_Scripts/
│   ├── 01_Validation/
│   ├── 02_Orthology/
│   ├── 03_Essentiality/
│   ├── 04_Human_Homology/
│   ├── 05_Integration/
│   └── 06_Supporting/
│
├── 04_Orthology_Analysis/
│
├── 05_Essentiality_Analysis/
│
├── 06_Human_Homology_Analysis/
│
├── 07_Final_Candidates/
│
├── 08_Documentation/
│
├── tests/
│   ├── test_units.py
│   └── test_pipeline_real_data.py
│
├── README.md
├── CITATION.cff
├── environment.yml
├── requirements.txt
└── .gitignore
```

The structure above describes the intended organization; consult the actual repository for the current filenames and locations.

## 9. Installation and Requirements

### Software Requirements

- Linux or Ubuntu through WSL.
- Python 3.
- OrthoFinder.
- BLAST+.
- Required Python packages.
- Reference protein databases.

### Clone the Repository

```bash
git clone https://github.com/Anupam22327/Orientia_Drug_Target_Identification.git

cd Orientia_Drug_Target_Identification
```

### Install Python Dependencies

If the requirements file is available:

```bash
python -m pip install -r requirements.txt
```

If using Conda:

```bash
conda env create -f environment.yml
conda activate orientia-targets
```

The environment file and requirements should be checked for the actual software versions before reproducing the analysis.

## 10. Running the Analysis

The workflow is designed as a modular pipeline.

The general execution order is:

1. Validate the input proteomes.
2. Run or inspect OrthoFinder results.
3. Summarize orthogroups.
4. Filter DEG BLASTP results.
5. Select best DEG hits.
6. Generate orthogroup-level essentiality summaries.
7. Summarize human homology results.
8. Integrate candidate evidence.
9. Generate final candidate summaries and FASTA files.

Run individual Python scripts using:

```bash
python path/to/script.py
```

For exact script paths, input locations, command-line arguments and database requirements, refer to the corresponding documentation and script help.

**Note:** A clean end-to-end execution should be completed before treating the entire pipeline as independently reproducible.

## 11. Limitations

This project is based on computational sequence analysis and evidence integration.

Important limitations include:

- DEG similarity does not experimentally confirm essentiality in *Orientia tsutsugamushi*.
- Sequence similarity thresholds are screening criteria and may not capture every functional relationship.
- Absence of a qualifying human BLASTP hit does not establish host safety.
- The selected human reference database and search settings influence the results.
- The historical and recreated best-hit outputs contain documented tie-selection differences.
- The orthogroup essentiality summaries contain documented differences that require careful interpretation.
- No molecular docking, molecular dynamics, ADMET analysis or experimental validation has been completed.
- CEG analysis was attempted but could not be completed because of a DNS/network issue.

The final candidates should therefore be considered preliminary computationally prioritized proteins requiring further biological and experimental investigation.

## 12. Future Directions

Potential extensions of this project include:

1. Improved functional annotation of prioritized proteins.
2. Protein domain and pathway analysis.
3. Protein structure prediction and structural validation.
4. Druggability and binding-pocket assessment.
5. Molecular docking with suitable compound libraries.
6. Molecular dynamics simulations.
7. ADMET and toxicity prediction.
8. Experimental validation of selected targets.

## 13. Scientific Significance

This project demonstrates how comparative genomics and protein sequence analysis can be integrated to generate a rational shortlist of potential therapeutic targets.

By combining conservation across multiple bacterial strains, similarity to known essential proteins and human homology screening, the workflow provides a structured starting point for investigating potential drug targets in *Orientia tsutsugamushi*.

It also demonstrates the use of computational automation and reproducibility checks in a multi-stage bioinformatics research project.

## 14. Skills Demonstrated

- Comparative genomics
- Orthology and orthogroup analysis
- Protein FASTA processing
- BLASTP sequence similarity analysis
- DEG-based essentiality screening
- Human protein homology assessment
- Python programming
- Biopython and Pandas
- Linux and Ubuntu command-line tools
- Bioinformatics pipeline development
- Data integration and quality control
- Git and GitHub version control

## 15. Repository

**GitHub:**  
https://github.com/Anupam22327/Orientia_Drug_Target_Identification

## 16. Acknowledgements and References

The project uses established bioinformatics tools and biological reference resources.

Relevant resources:

- OrthoFinder: https://github.com/davidemms/OrthoFinder
- BLAST+: https://blast.ncbi.nlm.nih.gov/
- Database of Essential Genes: http://origin.tubic.org/deg/
- UniProt: https://www.uniprot.org/
- Biopython: https://biopython.org/
- NCBI: https://www.ncbi.nlm.nih.gov/

Please consult the original publications and database documentation for appropriate citations, version information and data provenance.

---

**Project category:** Computational Bioinformatics / Comparative Genomics / Drug Target Prioritization

**Research organism:** *Orientia tsutsugamushi*

**Analysis approach:** Orthology + Essentiality Evidence + Human Homology Screening

**Final historical prioritized set:** 31 orthogroups / 620 protein sequences

**Research status:** Computational candidate prioritization; experimental validation remains future work.
