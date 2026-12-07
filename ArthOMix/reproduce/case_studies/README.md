# Case studies (thesis Chapter 5, Results)

Four analyses on public NCBI GEO data, one per module. All input files are in the repository
(`data/examples/`, large files via Git LFS - run `git lfs pull` after cloning).

| Case study | Module | Dataset | Input files |
|---|---|---|---|
| 1 | Transcriptomics | GSE55457 (synovium, 13 RA / 10 controls) | `data/examples/transcriptomics_upload/probelevel/GSE55457_probe_expression_matrix.csv`, `GSE55457_sample_metadata.csv`, `GPL96_probe_to_gene_annotation.csv` |
| 2 | Methylomics | GSE71841 (CD4+ T cells, 450K, 12 RA / 12 controls) | `data/examples/methylomics_upload/gse71841_expression_matrix.csv` (beta values), `gse71841_sample_metadata.csv` |
| 3 | Cross-Omics | result tables of case studies 1 and 2 | produced by case studies 1 and 2 |
| 4 | Multi-Omics | GSE117931 (PBMC, 18 SSc / 19 controls, matched) | `data/examples/multiomics_upload/geo_multiomics/GSE117931_exp.csv`, `GSE117931_meth.csv`, `GSE117931_sample.csv` |

## Re-running

Two ways, both from the ArthOMix app root (the folder containing `global.R`), after `renv::restore()`:

1. **Scripts calling the application's own functions** (no browser needed):
   ```bash
   Rscript reproduce/case_studies/cs1_transcriptomics.R
   Rscript reproduce/case_studies/cs2_methylomics.R
   Rscript reproduce/case_studies/cs3_crossomics.R      # needs the outputs of cs1 and cs2
   Rscript reproduce/case_studies/cs4_multiomics.R
   ```
   Outputs are written to `reproduce/case_studies/output/` (not tracked; override with `CS_OUT_DIR`).

2. **Driving the real interface in a headless browser** (shinytest2): see `gui_20261008/README.md`.

## Results with the current code (recomputed 6 December 2026, commit fc40f1b)

Three fixes of 3-4 December 2026 change case studies 2 to 4. The interface captures in
`gui_20261008/` and the thesis screenshots show the version of 8 October 2026.

| Case study | Version of 8 October 2026 | Current code | Change responsible |
|---|---|---|---|
| 1 | 1,217 / 257 / 22 genes; female-only model refused | unchanged | - |
| 2 | SVA tab: 268 CpGs at FDR < 0.05 (bacon always applied); DMP tab: 0 | 0 on both tabs; the panel says limma p-values were used because the analysis has 24 samples | 086c13d: bacon only with >= 40 samples and estimated inflation > 1 (a label-permutation check gave significant CpGs in 14 of 20 permutations with the old rule) |
| 3 | 1 integrated gene (TRAT1, mean; FKBP5, smallest FDR); 12 or 6 with the unadjusted run | 0 significant DMGs, 0 integrated genes | follows from case study 2; also 9bddb10 (Simes gene-level p-value; a gene needs at least one significant CpG) |
| 4 | out-of-fold AUROC 0.908 (0.81-1.00); single-pass AUC 0.942; hold-out 0.667 (0.01-1.00) | 0.887 (0.76-1.00); 0.842; hold-out 0.778 (0.29-1.00); same "chance" verdict | 23d85f0: the job runs in a separate R process (Mersenne-Twister) instead of `future` (L'Ecuyer-CMRG), so seed 1 seals a different six samples |

`cs4_multiomics.R` runs both random-number paths and marks the current one (`A_sync`) as primary.

**Case study 4 differs between computers.** On www.arthomix.com (Linux, 7 December 2026) the same default run gives BER 0.171, out-of-fold AUROC 0.917 (0.81-1.00), single-pass AUC 0.912 and hold-out AUROC 0.667 (0.13-1.00), with the same "chance" verdict. The 5,000-feature variance cap in Biomarker Discovery is applied to blocks that the Dataset Workspace has already scaled to unit variance, so every feature has variance 1 and the features kept are decided by rounding differences of about 1e-15 (`output/cs4_variance_prefilter_diagnostic.csv`), which differ between platforms. This is a known defect, disclosed in the thesis (Section 5.4.4) and not fixed in v1.0.1-thesis.

Outputs of the October scripts, where kept locally, are in `output/version_20261008/` (the
`output/` folder is not tracked).

## Doing case study 1 by hand in the app

1. Start the app (`shiny::runApp()` from the app root) and open **Transcriptomics**.
2. Open the **Differential Expression** sub-module and choose **Upload your own data**.
3. Upload the three files listed above (matrix, metadata, annotation) and set the data type to
   **Normalized (TPM/FPKM/CPM)**.
4. Keep the defaults (group column, RA vs HC, limma, adjusted p < 0.05, |log2FC| > 0.5) and run:
   14,295 genes tested, 1,217 significant.
5. Set the second column to `sex` with **Adjust for this column as a covariate** and run again:
   257 significant.
6. Choose **Filter to one level of this column** with level `F`: the model is refused because only
   2 of the 12 women are controls.

## Why the September 2026 case study 3 result (HLA-DQA1 + HLA-DQB1) is not reproduced

On 2026-09-08 case study 3 reported two convergent genes, HLA-DQA1 and HLA-DQB1, from CS1's
sex-adjusted expression table (GSE55457) and CS2's SVA DMP table (GSE71841), with `min_fdr`
aggregation (run log: `ArthOMix_CaseStudy_RunLog_template.md` at commit 4766344; code at tag
`paper-case-studies-freeze-20260908`). The current scripts find no convergent HLA gene after sex
adjustment. The cause is the expression input, not the integration step:

| Gene (sex-adjusted) | Sept 2026: probe-level table | Now: gene-level (probes collapsed) | Methylation, both runs |
|---|---|---|---|
| HLA-DQA1 | log2FC 1.72, FDR 0.028 | log2FC 1.22, FDR 0.12 | Δβ −0.37, FDR 0.014 |
| HLA-DQB1 | log2FC 1.61, FDR 0.024 | log2FC 0.38, FDR 0.46 | Δβ +0.21, FDR 0.030 |

- In September the expression table was probe-level: GPL96 has 10 probes for HLA-DQB1 (8 are
  cross-hybridising `_x_at` probes) and the join kept one of them. The application now collapses
  probes to one value per gene (from `GPL96_probe_to_gene_annotation.csv`) before testing; at gene
  level neither HLA gene is significant after sex adjustment.
- The methylation values are identical in both runs, and both genes pass the old (|Δβ| ≥ 0.10)
  and new (≥ 0.02) methylation thresholds, so the threshold change is not the cause.
- Conclusion: the September convergence depended on which probe represented each gene and does
  not survive gene-level summarisation. Figures from `output/cs1_de_sex_adjusted.csv` and
  `output/cs3_results.rds` (`run2|min_fdr`); September values from the run log.
