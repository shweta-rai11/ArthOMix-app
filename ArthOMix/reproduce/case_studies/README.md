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
