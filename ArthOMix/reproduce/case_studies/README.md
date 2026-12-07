# Case studies (thesis Chapter 5)

Four analyses of public NCBI GEO data, one for each ArthOMix module, reported in Section 5.4 of the thesis.
This folder contains the scripts that repeat them, the expected results, and a record of how the results
changed during development.

## Datasets and input files

All input files are in the repository under `data/examples/`. Large files are stored with Git LFS, so run
`git lfs pull` after cloning.

| Case study | Module | Dataset | Input files |
|---|---|---|---|
| 1 | Transcriptomics | GSE55457: synovial tissue, 13 RA and 10 controls (Affymetrix GPL96) | `transcriptomics_upload/probelevel/GSE55457_probe_expression_matrix.csv`, `GSE55457_sample_metadata.csv`, `GPL96_probe_to_gene_annotation.csv` |
| 2 | Methylomics | GSE71841: CD4+ T cells, 12 RA and 12 controls (Illumina 450K, beta values) | `methylomics_upload/gse71841_expression_matrix.csv`, `gse71841_sample_metadata.csv` |
| 3 | Cross-Omics | The result tables of case studies 1 and 2 | Produced by case studies 1 and 2 in the same session |
| 4 | Multi-Omics | GSE117931: PBMC, 18 systemic sclerosis and 19 controls, matched expression and methylation | `multiomics_upload/geo_multiomics/GSE117931_exp.csv`, `GSE117931_meth.csv`, `GSE117931_sample.csv` |

## How to repeat the case studies

### In the interface

Follow Tutorials 1 to 4 of the [user guide](../../docs/USER_GUIDE.md), on
[www.arthomix.com](https://www.arthomix.com) or on a local instance. Each tutorial gives every click and the
expected value at each step. Points that are easy to miss:

- **Case study 1.** Upload the data on the **Differential Expression** page, which has the feature-annotation
  box that maps probes to genes. The Dataset page has no such box, so the analysis would run on probes instead
  of genes.
- **Case study 2.** Set **Dataset type** to **450K** (the default is EPIC).
- **Case study 3.** Run it in the same browser session as case studies 1 and 2. Run the SVA tab of case study 2
  last, because Cross-Omics uses the most recent methylation run.
- **Case study 4.** In Biomarker Discovery, set **Outcome variable** to `group`; the selector starts on the
  first metadata column, `sample`.

### By script

The scripts call the application's own functions; no browser is needed. Run them from the application folder
(the folder that contains `global.R`) after `renv::restore()`:

```sh
Rscript reproduce/case_studies/cs1_transcriptomics.R
Rscript reproduce/case_studies/cs2_methylomics.R
Rscript reproduce/case_studies/cs3_crossomics.R      # uses the outputs of cs1 and cs2
Rscript reproduce/case_studies/cs4_multiomics.R
```

Results are written to `reproduce/case_studies/output/`, which is not tracked by git. Set `CS_OUT_DIR` to
write them elsewhere.

### By driving the interface in a headless browser

The shinytest2 scripts in [`gui_20261008/`](gui_20261008/README.md) click through the real interface and save
the text of each result panel.

## Expected results (release v1.0.1-thesis)

| Case study | Result | Conclusion |
|---|---|---|
| 1 | 14,295 genes tested. RA vs controls: 1,217 significant genes (530 up, 687 down). Adjusted for sex: 257 (119 up, 138 down). Women only: the model is refused, because only 2 of the 12 women are controls | Adjusting for sex changes the result considerably; a single-sex model is not possible in this cohort |
| 2 | 485,577 CpGs tested. SVA tab: genomic inflation 0.74, bacon inflation 0.86 and bias -0.125; limma p-values are used because bacon needs at least 40 samples; 0 significant CpGs. DMP tab: 0 significant CpGs | No differential methylation at FDR < 0.05 in this small cohort |
| 3 | 22,525 genes analysed; 233 significant DEGs (sex-adjusted run), 0 significant DMGs, 0 integrated genes, with either CpG aggregation. Unadjusted run: 1,051 DEGs, 0 integrated genes | No convergence between the two layers |
| 4 | See the next table | Hold-out performance is not distinguishable from chance |

**Case study 4 depends on the computer.** Two runs with identical settings give these results:

| | www.arthomix.com (Linux), 7 December 2026 | `cs4_multiomics.R` on macOS |
|---|---|---|
| Components, keepX per block | 1, 20 and 20 | 1, 20 and 20 |
| Balanced error rate / overall error rate (cross-validated) | 0.171 / 0.168 | 0.204 / 0.200 |
| Out-of-fold AUROC (5 folds x 5 repeats, n = 31) | 0.917 (95% CI 0.81-1.00) | 0.887 (95% CI 0.76-1.00) |
| ROC plot label (single 5-fold pass) | AUC = 0.912 | AUC = 0.842 |
| Sealed hold-out, 6 samples | AUROC 0.667 (0.13-1.00), balanced error rate 0.333 | AUROC 0.778 (0.29-1.00), balanced error rate 0.167 |
| Application verdict | not distinguishable from chance | not distinguishable from chance |

The difference is caused by a known defect. The Biomarker Discovery variance cap (5,000 features per block) is
applied after the Dataset Workspace has scaled every feature to unit variance. All features then have the same
variance, and which ones are kept is decided by rounding differences of about 10^-15, which differ between
platforms. On macOS, the 5,000 kept expression features include 1,262 of the 5,000 most variable ones, against
1,201 expected by chance (`output/cs4_variance_prefilter_diagnostic.csv`). The defect is disclosed in the thesis
(Section 5.4.4) and is not fixed in `v1.0.1-thesis`.

`cs4_multiomics.R` also runs a manual two-component model and the random-number path used before December 2026.
The run used by the application is labelled `A_sync`.

## History of changes

Three corrections made on 3 and 4 December 2026, before the release, changed case studies 2 to 4. The values of
the interface runs of 8 October 2026 are kept here for transparency; the thesis reports the release values.

| Case study | Version of 8 October 2026 | Release v1.0.1-thesis | Correction |
|---|---|---|---|
| 1 | 1,217 / 257 genes; women-only model refused | unchanged | none |
| 2 | SVA tab: 268 CpGs at FDR < 0.05 (bacon always applied); DMP tab: 0 | 0 on both tabs | `086c13d`: bacon only with at least 40 samples and an estimated inflation above 1. With the old rule, a label-permutation check gave significant CpGs in 14 of 20 permutations |
| 3 | 1 integrated gene (TRAT1 with mean aggregation; FKBP5 with the smallest-FDR CpG); 12 or 6 with the unadjusted run | 0 significant DMGs, 0 integrated genes | Follows from case study 2; also `9bddb10` (Simes gene-level p-value; a gene needs at least one significant CpG) |
| 4 | Out-of-fold AUROC 0.908 (0.81-1.00); single-pass AUC 0.942; hold-out 0.667 (0.01-1.00) | See the table above; same verdict | `23d85f0`: the analysis runs in a separate R process with R's default random-number generator (Mersenne-Twister) instead of `future` (L'Ecuyer-CMRG), so the same seed reserves a different six samples |

Outputs of the October 2026 scripts, where kept, are in `output/version_20261008/` (not tracked).

### Why the September 2026 result of case study 3 is not reproduced

On 8 September 2026, case study 3 reported two convergent genes, HLA-DQA1 and HLA-DQB1 (sex-adjusted expression
from case study 1, SVA methylation from case study 2, smallest-FDR CpG aggregation; code at tag
`paper-case-studies-freeze-20260908`). The current scripts find no convergent HLA gene after sex adjustment. The
cause is the expression input, not the integration step:

| Gene (sex-adjusted) | September 2026: probe-level table | Now: gene-level (probes collapsed) | Methylation, both runs |
|---|---|---|---|
| HLA-DQA1 | log2FC 1.72, FDR 0.028 | log2FC 1.22, FDR 0.12 | Δβ −0.37, FDR 0.014 |
| HLA-DQB1 | log2FC 1.61, FDR 0.024 | log2FC 0.38, FDR 0.46 | Δβ +0.21, FDR 0.030 |

- In September, the expression table was at probe level. GPL96 has 10 probes for HLA-DQB1 (8 of them
  cross-hybridising `_x_at` probes), and the join kept one of them. The application now collapses probes to one
  value per gene, using `GPL96_probe_to_gene_annotation.csv`, before testing. At gene level, neither HLA gene is
  significant after sex adjustment.
- The methylation values are identical in both runs, and both genes pass the old (|Δβ| ≥ 0.10) and the new
  (≥ 0.02) methylation thresholds, so the threshold change is not the cause.
- The September convergence therefore depended on which probe represented each gene and does not survive
  gene-level summarisation. Values from `output/cs1_de_sex_adjusted.csv` and `output/cs3_results.rds`
  (`run2|min_fdr`); September values from the run log at commit `4766344`.
