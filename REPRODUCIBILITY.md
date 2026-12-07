# ArthOMix reproducibility status

Updated 6 December 2026 (main, commit fc40f1b). This file replaces the version of September 2026,
whose statements were overtaken by the work of 1-5 December 2026 (see the git history of this file
for the old text). The detailed record is in [`ArthOMix/reproduce/README.md`](ArthOMix/reproduce/README.md).

## Precomputed results shipped with the app

- Every one of the 140 files under `ArthOMix/data/preloaded/` is traced in
  `ArthOMix/reproduce/provenance/provenance.csv`: 123 are byte-identical (SHA-256) to an output of the
  analysis runs reported in the thesis and 17 are derived from one, or from a public download, by a
  recorded step. None is unverified. `verify_provenance.py` re-checks the hashes; it needs clones of
  the analysis repositories and the author's thesis Dropbox folder.
- The scripts of those analyses are copied unchanged into `ArthOMix/reproduce/original_pipelines/`,
  with the run order of each pipeline in `ArthOMix/reproduce/README.md`. The analysis repositories
  (Research_Q2_TRANSCRIPTOMICS_sexstratified, TRANSCRIPTOMICS, METHYLOMICS, MULTIOMICS,
  INTEGRATED_OMICS) are public on github.com/shweta-rai11.
- `ArthOMix/tests/testthat/test-app-thesis-consistency.R` checks the bundled files against 34
  numbers quoted in Chapters 2-4.
- What cannot be done from this repository alone: the raw data and large intermediates (about 25 GB
  for methylomics) are not tracked, and 67 of the 140 files trace to the author's Dropbox copies of
  the thesis runs rather than to a git repository. The three cross-omics eQTL/mQTL tables are
  rebuilt byte-identically from public inputs by `reproduce/crossomics/02_thesis_eqtl_mqtl_tables.py`,
  and `GSE89408_raw.rds` was re-checked against GEO (`reproduce/transcriptomics/02_check_gse89408_raw.R`).

## Re-runs of the app's own code paths

`ArthOMix/reproduce/{transcriptomics,methylomics,multiomics,crossomics}/` hold scripts that run the
app's live functions on the bundled or raw data and compare the result with the stored tables. The
methylomics and multi-omics comparisons were written in September 2026 against the tables the app
shipped then; on 4 December 2026 those tables were replaced by the thesis versions (for example dmrff
DMRs and 7 / 0 / 17 SVA DMPs), so their recorded agreement figures refer to the earlier tables and
have not been recomputed.

The multi-omics anti-TNF cohort (Tao et al. 2021) is GEO SuperSeries GSE138747, with sub-series
GSE138746 (RNA-seq) and GSE138653 (EPIC methylation). Its RNA-seq counts exist only as a GEO
supplementary file, so they cannot be fetched through the app's series-matrix reader and are
provided as an upload example in `ArthOMix/data/examples/multiomics_upload/`. The September 2026
nested cross-validation re-runs on this cohort (`reproduce/multiomics/02_all_arms.R`) found no
response signal distinguishable from chance in any of 12 arms.

## Case studies of thesis Chapter 5

`ArthOMix/reproduce/case_studies/` re-runs the four case studies with the app's own functions.
Fixes of 3-4 December 2026 changed the results of case studies 2 to 4; both the October 2026 and the
current values are listed in `ArthOMix/reproduce/case_studies/README.md`.

## Software environment

`ArthOMix/renv.lock` pins every R package (R 4.4.2; mixOmics 6.37.0 and TwoSampleMR 0.7.8 from
GitHub commits). The deployment image is built from `deploy/huggingface/Dockerfile.base`
(rocker/r-ver:4.4.2); MOFA's Python package mofapy2 is installed there and is not managed by renv.
Live DIABLO, SNF and MOFA results can differ in the last digits between arm64 and x86_64 machines.
