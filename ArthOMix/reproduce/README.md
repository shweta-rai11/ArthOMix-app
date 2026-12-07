# Reproducing ArthOMix and the results it ships with

This folder documents where every result bundled with ArthOMix comes from and how to produce it again.
A summary for readers is in the top-level [REPRODUCIBILITY.md](../../REPRODUCIBILITY.md). This folder answers two questions:

1. **Where does each precomputed result in the app come from?** See `provenance/`.
   Every file under `data/preloaded/` is traced to the analysis run reported in the thesis
   (the PhD thesis *Sex-stratified potential biomarker identification in rheumatoid arthritis*, University of Lethbridge, 2026), with the script that wrote it and its SHA-256.
2. **How do I run the same analyses again?** See `original_pipelines/` (the thesis-version analysis
   scripts, copied unchanged) and the run order below.

The app itself is reproducible from the repository: `renv.lock` pins every R package (including
mixOmics 6.37.0 and TwoSampleMR 0.7.8, the versions the thesis results were computed with), the
Docker image is built from `Dockerfile.base`, and the test suite (`tests/testthat/`) includes
`test-app-thesis-consistency.R`, which checks that the bundled files give the numbers quoted in
Chapters 2-4.

## Folder contents

| Folder | What it holds |
|---|---|
| `provenance/` | `provenance.csv` (140 bundled files: source, source path, generating script, SHA-256), `verify_provenance.py` to re-check the hashes against the repositories and Dropbox, README |
| `original_pipelines/` | The analysis scripts that produced the thesis results, one folder per source, named `<repository>@<commit>` (git) or `<name>_thesis_Dropbox_<folder>` (the thesis-run copy in Dropbox) |
| `transcriptomics/`, `methylomics/`, `multiomics/`, `crossomics/` | Scripts that re-run the app's own live code paths on the bundled data and compare with the stored results |
| `case_studies/` | The four Chapter 5 case studies: scripts, expected values, the headless-browser drivers (`gui_20261008/`) and the history of changes; see `case_studies/README.md` |
| `paper_checks/` | The full-suite runner (`run_full_suite.R`), test catalogue and traceability tables used for the thesis software-testing section, and the one-off helper scripts used to edit the thesis drafts (they contain local paths and are kept as a record, not meant to be re-run elsewhere) |

## The analysis pipelines and their run order

All pipelines are R 4.4.2. Each one is run from its own repository root; the copies here are for
reference and are byte-identical to the scripts in the repository or Dropbox folder named.

| Thesis chapter | Folder in `original_pipelines/` | Run order |
|---|---|---|
| Chapter 2, transcriptomics (sex-stratified) | `Research_Q2_TRANSCRIPTOMICS_sexstratified@51aecc7` | `scripts/00_shared/` in numeric order (`01_packages.R`, `02_data_loading.R`, `03_normalize_batch.R`, `04_apply_holdout.R`, `05_dge.R` ... `10_MR.R`, `10c`, `10d`, `10e`), then `scripts/goal2_sex_stratified/` `12` to `35` in numeric order |
| Chapter 2, earlier transcriptomics stages used by the app (QC, enrichment, deconvolution, nomogram tables) | `TRANSCRIPTOMICS@782b258` | numbered folders `01_DATA_PREPROCESSING` to `15_SUMMARY_FIGURES`, scripts inside each in numeric order; `UTILITIES/` is sourced by the others |
| Chapter 3, methylomics | `METHYLOMICS_thesis_Dropbox_Research_Q3_COPY` | as in its `README.md`: `01_DATA_PREPROCESSING` -> `02` -> `03` -> `04` (SVA DMPs) -> `05` (dmrff DMRs) -> `06` (WGCNA) -> `07` -> `08` (MR, coloc) -> `09a`/`09b`/`09c` -> `10` (diagnostic models; `models/52_run_all.sh`) -> `11`; `make all` runs the same order |
| Chapter 3, methylomics QC tables | `METHYLOMICS@8364c0c` | `methylomics/script00_setup_env` -> `script01_dataload_QC` (only the QC tables in the app come from this version) |
| Chapter 4, multi-omics response models (GSE138746) | `MULTIOMICS@e3f7223` | `analyses/data_preparation/scripts`, then `analyses/01` to `07` in numeric order |
| Chapter 4, integrated analyses (cross-omics evidence, response screen, joint models, SNF, MOFA+) | `INTEGRATED_OMICS_thesis_Dropbox_COMBINED` | folders `01_study_design_and_cohorts` to `27_MOFA_on_susceptibility_panel` in numeric order; each folder's `scripts/` in numeric order |
| Chapter 4, cross-omics biomarker genes and convergence tests | `CROSSOMICS_thesis_Dropbox_Research_Q4_COPY` | `cross_Omics_Sexstratified_COPY/scripts/01` (eQTL/mQTL table) then `02` (MR-stage mQTL MR); `CROSS_OMICS_BIOMARKERS/SCRIPT/01` to `05`; `MULTIOMICS/SCRIPT/00` to `07` |

The analysis repositories are public:

| Repository | Chapter |
|---|---|
| https://github.com/shweta-rai11/Research_Q2_TRANSCRIPTOMICS_sexstratified | 2 (transcriptomics, sex-stratified) |
| https://github.com/shweta-rai11/TRANSCRIPTOMICS | 2 (earlier transcriptomics stages) |
| https://github.com/shweta-rai11/METHYLOMICS | 3 (methylomics; `main` holds the thesis-version scripts) |
| https://github.com/shweta-rai11/MULTIOMICS | 4 (multi-omics response models) |
| https://github.com/shweta-rai11/INTEGRATED_OMICS | 4 (integrated and cross-omics analyses) |
| https://github.com/shweta-rai11/ArthOMix-app | 5 (the application; release `v1.0.1-thesis`, commit `7a5600f`) |

`provenance.csv` (column `generating_script`) names the script, inside these folders, that wrote
each bundled file.

## Raw inputs

None of the raw data is in this repository; every pipeline downloads or reads it from the public
source.

| Data | Source | Used in |
|---|---|---|
| Whole-blood expression, RA vs control | GEO GSE93272, GSE110169 (training); GSE15573 (external blood validation) | Chapter 2 |
| Synovial RNA-seq | GEO GSE89408 (series matrix and supplementary counts) | Chapter 2 (cross-tissue) |
| Whole-blood 450K methylation | GEO GSE42861 (689 samples) | Chapter 3 |
| External methylation cohort | GEO GSE111942 | Chapter 3 (external validation) |
| Additional diagnostic cohort | ArrayExpress E-MTAB-6988 | Chapter 3 (stored AUCs only) |
| Anti-TNF response cohort, expression + methylation | GEO GSE138747 (SuperSeries of GSE138746, RNA-seq, and GSE138653, EPIC methylation) | Chapter 4 |
| External response replication | GEO GSE15258, GSE137634 | Chapter 4 |
| RA GWAS (outcome) | Ishigaki et al. 2022, GWAS Catalog GCST90132223 (European); Okada et al. 2014, OpenGWAS ieu-a-832; BioBank Japan (cross-ancestry); Stahl et al. 2010 | Chapters 2-4 |
| cis-eQTL instruments | eQTLGen (whole blood) | Chapters 2 and 4 |
| cis-mQTL instruments | GoDMC | Chapters 3 and 4 |

Large intermediates (`data/raw`, `data/processed`, about 25 GB for methylomics alone) are not
tracked in any repository.

## What cannot be reproduced from this folder alone

- The cross-omics eQTL/mQTL tables come from
  `CROSSOMICS_thesis_Dropbox_Research_Q4_COPY/cross_Omics_Sexstratified_COPY/scripts/01_cross_omics_eqtl_mqtl_biomarkers.R`
  followed by `crossomics/02_thesis_eqtl_mqtl_tables.py`, which applies the thesis-version edits
  (within-sex MR FDR, dmrff methylation evidence) from public inputs and rebuilds the three bundled
  tables byte-identically (`--check`). The cross-omics scripts contain absolute paths to the
  author's thesis folders; set `Q2`, `Q3` and `OUT` at the top of each before running it.
- Every one of the 140 bundled files is checked: 123 are byte-identical to a thesis pipeline output
  and 17 are derived from one (or from GEO) by a recorded, re-checkable step
  (`provenance/provenance.csv`).
- Results of a live re-run in the app (DIABLO, SNF, MOFA+) can differ in the last digits between
  machines with different CPU architectures (arm64 vs x86_64) even with the same seed and packages.
- Case study 3's September 2026 HLA-DQA1/DQB1 convergence came from a probe-level table; at gene
  level it does not reproduce (`case_studies/README.md`).
- Case studies 2 to 4 give other values with the release than in the October 2026 interface
  runs, because of three fixes of 3-4 December 2026 (bacon only with >= 40 samples; Simes gene-level
  p-value in Cross-Omics; Multi-Omics jobs in a separate process with the default random-number
  generator). `case_studies/README.md` lists both sets of values.
- Case study 4 (Multi-Omics) gives different values on different computers, because the
  Biomarker Discovery variance cap is applied to blocks already scaled to unit variance (a known
  defect, disclosed in the thesis, Section 5.4.4). `case_studies/README.md` gives the values from the
  web server and from the script on macOS.
