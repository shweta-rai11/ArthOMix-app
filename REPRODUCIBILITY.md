# Reproducibility of ArthOMix

This document explains what can be reproduced from this repository, how to do it, and where the limits
are. It covers the release reported in the thesis *Sex-stratified potential biomarker identification in
rheumatoid arthritis* (Sweta Rai, University of Lethbridge, 2026).

| | |
|---|---|
| Release | [`v1.0.1-thesis`](https://github.com/shweta-rai11/ArthOMix-app/releases/tag/v1.0.1-thesis), commit `7a5600f` |
| Documentation release | [`v1.0.2-thesis`](https://github.com/shweta-rai11/ArthOMix-app/releases/tag/v1.0.2-thesis): the same analysis code as `v1.0.1-thesis`, with the software manual and the updated documentation |
| R version | 4.4.2 |
| Package lock file | [`ArthOMix/renv.lock`](ArthOMix/renv.lock) |
| Container | [`ArthOMix/Dockerfile`](ArthOMix/Dockerfile), base image built from [`ArthOMix/deploy/huggingface/Dockerfile.base`](ArthOMix/deploy/huggingface/Dockerfile.base) (rocker/r-ver:4.4.2, Ubuntu Linux) |
| Detailed record | [`ArthOMix/reproduce/README.md`](ArthOMix/reproduce/README.md) |
| Last updated | 7 December 2026 |

---

## 1. Software environment

`renv.lock` fixes the version of every R package, including mixOmics 6.37.0 and TwoSampleMR 0.7.8, which
are installed from pinned GitHub commits. A rebuilt environment therefore uses the same versions with which
the results were produced. The Docker image installs the same set; the Python package `mofapy2`, used by
MOFA+, is installed in the image and is not managed by renv.

To set up the environment, follow [Getting started](README.md#run-it-on-your-own-computer) in the README:
clone with Git LFS, check out `v1.0.1-thesis`, and either build the Docker image or run `renv::restore()`
from the `ArthOMix/` folder.

## 2. Precomputed results bundled with the application

The *Preloaded* data source shows results of the analyses reported in Chapters 2 to 4 of the thesis.

- **Every file is traced.** All 140 files under `ArthOMix/data/preloaded/` are listed in
  [`reproduce/provenance/provenance.csv`](ArthOMix/reproduce/provenance/provenance.csv) with their source,
  the script that wrote them and a SHA-256 checksum. 123 are byte-identical to an output of the thesis
  analysis runs; the other 17 are derived from such an output, or from a public download, by a recorded
  step. No file is unverified.
- **The scripts are included.** The analysis scripts that produced these files are copied unchanged into
  [`reproduce/original_pipelines/`](ArthOMix/reproduce/original_pipelines/), one folder per source, and
  their run order is given in [`reproduce/README.md`](ArthOMix/reproduce/README.md). The analysis
  repositories are public at [github.com/shweta-rai11](https://github.com/shweta-rai11).
- **Consistency is tested.** `tests/testthat/test-app-thesis-consistency.R` checks the bundled files
  against 34 values quoted in Chapters 2 to 4.
- **Selected files are rebuilt from public data.** The three cross-omics eQTL/mQTL tables are rebuilt
  byte-identically from public inputs (`reproduce/crossomics/02_thesis_eqtl_mqtl_tables.py --check`), and
  `GSE89408_raw.rds` is checked against GEO (`reproduce/transcriptomics/02_check_gse89408_raw.R`).

## 3. Case studies (thesis Chapter 5)

The four case studies use public GEO data whose input files are included in `ArthOMix/data/examples/`.
They can be repeated in two ways:

1. **In the interface**, at [www.arthomix.com](https://www.arthomix.com) or on a local instance, by following
   Tutorials 1 to 4 of the [user guide](ArthOMix/docs/USER_GUIDE.md). Each tutorial lists the expected values.
2. **By script**, with the application's own functions and no browser:

   ```sh
   cd ArthOMix
   Rscript reproduce/case_studies/cs1_transcriptomics.R
   Rscript reproduce/case_studies/cs2_methylomics.R
   Rscript reproduce/case_studies/cs3_crossomics.R    # uses the outputs of cs1 and cs2
   Rscript reproduce/case_studies/cs4_multiomics.R
   ```

Expected values and the history of changes are in
[`reproduce/case_studies/README.md`](ArthOMix/reproduce/case_studies/README.md).

## 4. Known limitations

| Limitation | Effect | Where documented |
|---|---|---|
| Raw data and large intermediates (about 25 GB for methylomics) are not in any repository | The thesis pipelines must download the public data again before they can be re-run | `reproduce/README.md`, *Raw inputs* |
| 67 of the 140 bundled files trace to the author's archived copies of the thesis runs rather than to a git repository | Their checksums can be verified only with access to that archive (`verify_provenance.py`) | `reproduce/provenance/README.md` |
| Multi-Omics case study 4 gives different numbers on different computers | On www.arthomix.com (Linux): out-of-fold AUROC 0.917, hold-out AUROC 0.667. With the script on macOS: 0.887 and 0.778. The conclusion (hold-out performance not distinguishable from chance) is the same. Cause: the 5,000-feature variance cap in Biomarker Discovery is applied to blocks that have already been scaled to unit variance, so the features kept are decided by floating-point rounding. This defect is disclosed and not fixed in `v1.0.1-thesis` | Thesis Section 5.4.4; `reproduce/case_studies/README.md` |
| Live DIABLO, SNF and MOFA+ runs can differ in the last digits between arm64 and x86_64 machines | Small numerical differences with the same seed and packages | This file |
| Some re-run scripts in `reproduce/methylomics/` and `reproduce/multiomics/` were compared with the tables the application shipped in September 2026 | Their recorded agreement figures refer to those earlier tables and have not been recomputed for the December 2026 tables | `reproduce/README.md` |

## 5. Changes that affect reported results

Three corrections made on 3 and 4 December 2026, before the release, changed the results of case studies
2 to 4 compared with the interface runs of 8 October 2026:

- **Bacon correction (Methylomics).** Bacon is now applied only with at least 40 samples and an estimated
  inflation above 1 (commit `086c13d`). Case study 2: 0 significant CpGs instead of 268.
- **Gene-level methylation p-value (Cross-Omics).** The mean mode now uses a Simes combination, and a gene
  needs at least one significant CpG (commit `9bddb10`). Case study 3: 0 integrated genes.
- **Random-number generator (Multi-Omics).** Analyses now run in a separate R process with R's default
  generator (commit `23d85f0`), so the same seed reserves a different hold-out sample. Case study 4 values
  changed; the verdict did not.

The thesis reports the results of the release. The earlier values are kept in
`reproduce/case_studies/README.md` for transparency.

## 6. Reporting a problem

If a result cannot be reproduced, please open a
[GitHub issue](https://github.com/shweta-rai11/ArthOMix-app/issues). Include the release or commit, how you
ran the application (web, Docker or R), your operating system and processor architecture, and the
parameter table that the application shows with the result.
