# 09b: feature selection with LASSO + Boruta + RFE

Design 2 of the feature-selection stage: LASSO, Boruta and RFE instead of LASSO, random forest and SVM-RFE (`../09a_FEATURE_SELECTION_LASSO_RF_SVMRFE`).
RFE here is `caret::rfe` with a random-forest wrapper tuned by ROC, not SVM-RFE, so this design shares no selector except LASSO
with design 1. LASSO sees the same matrix and seeds in both designs (checked in scripts 13 and 14: the selection frequencies are identical).
Boruta keeps "Confirmed" CpGs only (maxRuns 200, 500 trees). Panel = at least 2 of 3 selectors; all three is reported alongside.
Training fold only.

## Scripts (`SCRIPT/`)

| Script | Candidate pool | Output suffix |
|---|---|---|
| `09_feature_selection_lbr.R` | MR-prioritised CpGs (`08_MENDELIAN_RANDOMISATION/TABLE/FS_input_{sex}.csv`) | `_lbr` |
| `10_feature_selection_lbr_moduledmr.R` | module x DMR CpGs: 864 female, 733 male (about 45 min, RFE dominates) | `_lbr_moduledmr` |
| `13_lbr_moduledmr_selector_diagnostics.R` | saves Boruta importance, the Boruta shadow threshold and RFE importance for the figures; refit must reproduce script 10 or it stops | `_lbr_moduledmr` |
| `14_feature_selection_lbr_moduledmr_pooled.R` | union of the two pools, 1,527 CpGs, 483 training samples, sex as covariate (about 2 h) | `pooled_lbr_moduledmr` |

Script numbers are unchanged from the old `09_FEATURE_SELECTION`.

### One script per selection figure (draw only, refit nothing)

| Script | Draws | Selection scripts that must have run |
|---|---|---|
| `female_new_LBR.R` | `10_DIAGNOSTIC_CLASSIFICATION/FIGURE/6_modDMR_LBR/1_selection/Figure1_LBR_FEMALE_selection.png` | 09a `06`, `11`; 09b `10`, `13` |
| `male_new_LBR.R` | `.../Figure1_LBR_MALE_selection.png` | 09a `06`, `11`; 09b `10`, `13` |
| `combine_new_LBR.R` | `.../Figure1_LBR_COMBINED_selection.png` | 09a `12`; 09b `14` |

Each is the drawing code of `10_DIAGNOSTIC_CLASSIFICATION/SCRIPT/figures_tables/58_lbr_selection_composites.R` for one stratum. The header of each lists the
full upstream chain and the tables read (the LASSO CV curve and path come from the design 1 folder).

## What is here

- `TABLE/`: 39 files: `ensemble_votes_*_lbr*`, `feature_selection_summary_*`, `consensus_features_*`, `lasso_selection_frequency_*`,
  `boruta_decision_*`, `boruta_importance_*`, `boruta_shadow_*`, `rfe_profile_*`, `rfe_importance_*`.
- `FIGURE/`: 4 older figures for the MR pool (`lasso_selection_frequency_*_lbr.png`, `rfe_profile_*_lbr.png`). The module x DMR selection
  composites are made by `../10_DIAGNOSTIC_CLASSIFICATION/SCRIPT/figures_tables/58_lbr_selection_composites.R` from the tables here.

## Dependencies

Reads `data/processed/beta_raw.rds`, the train/test split, `08_MENDELIAN_RANDOMISATION` (09) and `07_MODULE_DMR_CONVERGENCE` (10).
Three reads go to design 1 through `fs_tab()`: `lasso_selection_frequency_{sex}_moduledmr.csv` (script 13),
`moduledmr_pooled_candidate_pool.csv` and `lasso_selection_frequency_pooled_moduledmr.csv` (script 14), so run 09a's `12` before `14`.
Other stages read these tables through `fs_tab("<file name>")` (`UTILITIES/SCRIPT/config.R`); file names containing `_lbr` resolve here.
`ChAMPdata` must not be loaded before `caret::rfe` (BiocGenerics masks `sort()` and `unique()`); see the header of script 10.

Run from the repository root with `export METH_ROOT="$PWD"`.

### Six-panel figure by sex and selector (added 2026-09-21)

`FIGURE/Feature_selection_LASSO_Boruta_RFE.png`: female (row 1) and male (row 2), one column per selector (LASSO, Boruta, RFE). Drawn by
`../09a_FEATURE_SELECTION_LASSO_RF_SVMRFE/SCRIPT/13_feature_selection_six_panel_figures.R`, which also draws the LASSO / random forest / SVM-RFE counterpart in 09a.
