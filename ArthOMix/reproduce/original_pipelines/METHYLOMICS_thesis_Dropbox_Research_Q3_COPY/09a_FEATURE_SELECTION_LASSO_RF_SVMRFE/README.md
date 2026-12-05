# 09a: feature selection with LASSO + random forest + SVM-RFE

Design 1 of the feature-selection stage. Three selectors run on the training fold only: LASSO (kept when chosen in at least
50% of 100 repeated 10-fold fits), random forest (Gini importance above its mean) and SVM-RFE (linear kernel, subset size at the
minimum 10-fold CV error). The panel is the CpGs chosen by at least 2 of the 3 selectors; the CpGs chosen by all 3 are reported
alongside. There is no Boruta here. The other two designs are in `../09b_FEATURE_SELECTION_LASSO_BORUTA_RFE` (LASSO + Boruta + RFE)
and `../09c_FEATURE_SELECTION_CELLDMC` (four selectors on the CellDMC pool).

## Scripts (`SCRIPT/`)

| Script | Candidate pool | Output suffix |
|---|---|---|
| `01_feature_selection.R` | MR-prioritised CpGs (`08_MENDELIAN_RANDOMISATION/TABLE/FS_input_{sex}.csv`, 14 to 16 per sex) | none |
| `04_feature_selection_noMHC.R` | same, extended-MHC CpGs removed (sources 01) | `_noMHC` |
| `05_feature_selection_dmp.R` | top 1,000 DMPs per sex by nominal p | `_dmp` |
| `06_feature_selection_moduledmr.R` | module x DMR CpGs: 864 female, 733 male | `_moduledmr` |
| `07_feature_selection_moduledmr_enet.R` | elastic-net (alpha 0.5) replaces LASSO on the module x DMR pool; forest and SVM-RFE reused | `_moduledmr_enet` |
| `12_feature_selection_moduledmr_pooled.R` | union of the two module x DMR pools, 1,527 CpGs, 483 training samples, sex as covariate | `pooled_moduledmr` |
| `02_diagnostic_panels_and_venn.R` | Venn, LASSO shrinkage path and coefficient direction, forest on the panel (reads the outputs above) | per input |
| `11_fs_diagnostic_curves_moduledmr.R` | saves the LASSO CV curve, LASSO path and forest OOB curve of `_moduledmr` as tables (same seeds as 02) | `_moduledmr` |
| `03_nested_cv.R` | nested cross-validation of the whole selection plus classifier procedure (MR pool) | none, `_noMHC` |

Script numbers are unchanged from the old `09_FEATURE_SELECTION`, so references in older notes still point to the right script.

### One script per selection figure (draw only, refit nothing)

| Script | Draws | Selection scripts that must have run |
|---|---|---|
| `female_new_LRS.R` | `10_DIAGNOSTIC_CLASSIFICATION/FIGURE/1_LASSO_SVM_RF_selection/Figure1_FEMALE_selection.png` | `06`, `11` |
| `male_new_LRS.R` | `.../Figure1_MALE_selection.png` | `06`, `11` |
| `combine_new_LRS.R` | `.../Figure1_COMBINED_selection.png` | `12` |

Each is the drawing code of `10_DIAGNOSTIC_CLASSIFICATION/SCRIPT/figures_tables/55_feature_selection_composites.R` for one stratum, and also writes
`10_DIAGNOSTIC_CLASSIFICATION/TABLE/Figure1_<STRATUM>_panel_cpgs.csv`. The header of each lists the full upstream chain and the tables read.

## What is here

- `TABLE/`: 94 files: `ensemble_votes_*` (one row per CpG with its selector votes), `feature_selection_summary_*`, `consensus_features_*`,
  selector outputs (`lasso_selection_frequency_*`, `rf_importance_*`, `svmrfe_rank_*`, `lasso_cv_curve_*`, `lasso_path_*`, `rf_oob_curve_*`,
  `rf_panel_importance_*`), `nested_cv_*`, and `moduledmr_pooled_candidate_pool.csv`. Suffixes are listed above.
- `FIGURE/`: 53 older base-R figures (Venn, LASSO path, forest OOB, SVM-RFE error and so on) for the MR pool, the no-MHC variant and
  the module x DMR pool. The current per-sex and combined selection composites are made by
  `../10_DIAGNOSTIC_CLASSIFICATION/SCRIPT/figures_tables/55_feature_selection_composites.R` from the `_moduledmr` and `pooled_moduledmr` tables here.

## Dependencies

Reads `data/processed/beta_raw.rds`, the train/test split written by `02_CELLTYPE_DECONVOLUTION`, `08_MENDELIAN_RANDOMISATION`
(01, 04), `03_DIFFERENTIAL_METHYLATION` (05) and `07_MODULE_DMR_CONVERGENCE` (06, 12); 07 and 11 reuse the saved selection objects. `UTILITIES/SCRIPT/fs_functions.R` holds the selectors. Other stages read
these tables through `fs_tab("<file name>")` from `UTILITIES/SCRIPT/config.R`, which finds the right design folder from the file name.
Design 2 (09b) reads three tables from here: the `_moduledmr` LASSO frequencies (identical LASSO) and the pooled candidate pool.

Run from the repository root with `export METH_ROOT="$PWD"`.

### Six-panel figure by sex and selector (added 2026-09-21)

`SCRIPT/13_feature_selection_six_panel_figures.R` draws, from the saved tables only, one figure per design with the female (row 1) and male (row 2)
result of each selector in one column: `FIGURE/Feature_selection_LASSO_forest_SVMRFE.png` (this design: LASSO, random forest, SVM-RFE) and
`../09b_FEATURE_SELECTION_LASSO_BORUTA_RFE/FIGURE/Feature_selection_LASSO_Boruta_RFE.png` (LASSO, Boruta, RFE). Same panels as the per-sex composites
in `10_DIAGNOSTIC_CLASSIFICATION/FIGURE/1_*` and `6_*`; the script writes into both folders.
