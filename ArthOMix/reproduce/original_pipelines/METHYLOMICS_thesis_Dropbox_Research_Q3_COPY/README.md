# Sex-stratified DNA-methylation biomarkers for rheumatoid arthritis (thesis Chapter 3)

Whole-blood 450K methylation pipeline on GSE42861 (689 samples), run separately
in females and males: QC, cell-type deconvolution, differential methylation
(with and without surrogate variables), DMRs, WGCNA, an mQTL Mendelian-
randomisation screen, ensemble feature selection, diagnostic classifiers with
internal and external validation (GSE111942), clinical-utility evaluation and
functional enrichment.

## Design (aligned with the transcriptomics chapter, 2026-09-16)

- **MR comes before feature selection and filters its input.** The module x DMR
  candidate CpGs (07) are screened by two-sample MR with GoDMC cis-mQTL
  instruments against the Ishigaki 2022 RA GWAS (08); the per-sex FDR-surviving
  CpGs (`FS_input_{sex}.csv`) are the only input to feature selection (09).
  A no-MHC variant of every downstream panel is produced alongside.
- **Selectors are LASSO, Random Forest and SVM-RFE**; the panel is the
  majority vote (>=2 of 3). Leakage-free nested CV re-derives the panel in
  every fold. Classifiers (10) are logistic regression, SVM, k-NN, RF, ANN and
  XGBoost.
- Every stage after cell-type deconvolution is run twice, once per sex.

## Layout

One folder per analysis, in run order. Each holds `SCRIPT/` (numbered, run in
order), `FIGURE/` and `TABLE/`.
Every figure and table lives only where its script writes it.

| Folder | Scripts | Key outputs |
| --- | --- | --- |
| `01_DATA_PREPROCESSING` | `01_setup_env.R` (one-time), `02_load_qc.R` | QC figures, `sample_metadata_qc.csv` |
| `02_CELLTYPE_DECONVOLUTION` | `01_celltype_deconvolution.R` | `celltype_fractions.{csv,png}` |
| `03_DIFFERENTIAL_METHYLATION` | `01_dmp_sexstratified.R` (+ sex x group interaction) | per-sex DMP tables, `gene_panel_interaction.csv` |
| `04_DIFFERENTIAL_METHYLATION_SVA` | `01_dmp_sva_sexstratified.R` | calibrated DMP tables, residuals for WGCNA |
| `05_DIFFERENTIALLY_METHYLATED_REGIONS` | `01_dmr_sexstratified.R` | `dmr_*_full.csv`, `biomarker_panel_*.csv` |
| `06_WGCNA` | `01_wgcna_sexstratified.R`, `02_module_preservation_hubs.R`, `03_wgcna_pooled_network.R`, `04_wgcna_pooled_module_trait_strata.R`, `05_wgcna_pooled_disease_module_venn.R`, `06_wgcna_pooled_composites.R` | module-trait tables, hub CpGs (kME/GS), cross-sex preservation Zsummary; pooled network (`WGCNA_pooled_*.csv`) and the transcriptomics-format composite figure set (`fig_wgcna_*_composite.png`, `fig_diseasemod_venn_*`, `fig_venn_*`, `fig_module_trait_disease_selection*`) |
| `07_MODULE_DMR_CONVERGENCE` | `01_venn_module_vs_dmr_female.R`, `02_..._male.R` | candidate CpG sets (top module x DMR) |
| `08_MENDELIAN_RANDOMISATION` | `01_extract_godmc_subset.sh`, `02_mr_instrument_prep.R`, `03_mr_screen.R`, `04_mr_coloc.R`, `05_mr_crossancestry.R` | `FS_input_{sex}[_noMHC].csv`, `mr_screen_*`, `coloc_results.csv`, `crossancestry_*` |
| `09a_FEATURE_SELECTION_LASSO_RF_SVMRFE` | `01_feature_selection.R`, `02_diagnostic_panels_and_venn.R`, `03_nested_cv.R`, `04_feature_selection_noMHC.R` (MR pool); `05`, `06`, `07`, `11`, `12` (DMP, module x DMR, combined pools) | `ensemble_votes_{sex}[_noMHC/_dmp/_moduledmr].csv` (panels), Venn, `nested_cv_summary.csv` |
| `09b_FEATURE_SELECTION_LASSO_BORUTA_RFE` | `09_feature_selection_lbr.R`, `10_feature_selection_lbr_moduledmr.R`, `13`, `14` | `ensemble_votes_{sex}_lbr[_moduledmr].csv` (LASSO + Boruta + RFE panels) |
| `09c_FEATURE_SELECTION_CELLDMC` | `08_feature_selection_celldmc.R` | `ensemble_votes_{sex}_celldmc.csv` (four selectors) |
| `10_DIAGNOSTIC_CLASSIFICATION` | `data_prep/` (training and external cohorts as beta matrices: `02`, `03`, `15`, `19`, `26`, `32`, `33`), `models/52_panel_eval.R` with `52_run_all.sh` (the one runner for every model), `figures_tables/` (`53`, `55`-`61`: figures and tables from the saved model results); see `SCRIPT/README.md` | `diag_auc_*`, `diag_pred_*` and the numbered `FIGURE/` sets (selection, module x DMR, MR, interaction, surrogate-variable, LASSO + Boruta + RFE) |
| `11_FUNCTIONAL_ENRICHMENT` | `01_gometh_enrichment.R` | GO/KEGG tables per CpG set, dotplots |

Shared pieces:

- `UTILITIES/SCRIPT/config.R` (paths, file registry, seed, fixed figure canvas) and `UTILITIES/SCRIPT/fs_functions.R` (the three selectors, shared by 09).
- `data/raw`, `data/processed`: inputs and `.rds` intermediates. Not tracked (about 25 GB).
- `results/logs`: run logs, created on each run. Not tracked.
- `08_MENDELIAN_RANDOMISATION/LEGACY_posthoc_panel_mr/`: the superseded design in which MR was run after feature selection on the final panels, kept for reference only.

## Running

R 4.4.2 with the packages installed by `make setup`. Run from the repository
root; the Makefile exports `METH_ROOT` so scripts find `config.R` (set it
yourself when running a script from elsewhere).

```
make check        # which inputs / key outputs are present
make setup        # one-time: packages, GSE42861 download, probe annotation
make all          # preprocess -> celltype -> dmp -> dmp_sva -> dmr -> network
                  #   -> convergence -> causal -> features -> classify -> enrichment
make features     # any single phase; upstream phases run first if missing
```

`make causal` needs the GoDMC flat files and the Ishigaki 2022 RA GWAS under
`data/raw` (paths in the Makefile header); `05_mr_crossancestry.R` also needs
an OpenGWAS token in `~/.Renviron`. The classifier phase runs its scripts in
dependency order: the granulocyte adjustment of the frozen internal panel
(`03`) must precede every classifier fit.

## Conventions

- Every figure uses the same 3000 x 2850 px, 300 dpi canvas from `config.R`, with no in-plot title; captions live in the chapter.
- The train/internal-test split is created once in `09a_FEATURE_SELECTION_LASSO_RF_SVMRFE/SCRIPT/01_feature_selection.R` (before any selection) and reused unchanged by nested CV and every classifier script.
