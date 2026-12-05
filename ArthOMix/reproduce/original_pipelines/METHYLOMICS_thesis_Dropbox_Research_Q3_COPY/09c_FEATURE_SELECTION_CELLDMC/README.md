# 09c: feature selection on the CellDMC pool (Pipeline 4)

Neither of the two main designs: four selectors (LASSO, random forest, SVM-RFE and Boruta) on the cell-type-specific CellDMC
candidate pools. The main designs are `../09a_FEATURE_SELECTION_LASSO_RF_SVMRFE` (LASSO + forest + SVM-RFE) and
`../09b_FEATURE_SELECTION_LASSO_BORUTA_RFE` (LASSO + Boruta + RFE). Boruta is included here so the two tree-based selectors
(forest Gini threshold versus Boruta shadow-feature test) can be compared directly. The panel is the CpGs chosen by at least 3
of the 4 selectors; strict consensus is 4 of 4. Training fold only.

## Script (`SCRIPT/`)

| Script | Candidate pool | Output suffix |
|---|---|---|
| `08_feature_selection_celldmc.R` | `02_CELLTYPE_DECONVOLUTION/TABLE/celldmc_candidates_{sex}.csv`: 86 female CpGs, top 1,000 of 15,211 male CpGs | `_celldmc` |

## What is here

- `TABLE/`: 14 files: `ensemble_votes_*`, `feature_selection_summary_*`, `consensus_features_*`, `lasso_selection_frequency_*`,
  `rf_importance_*`, `svmrfe_rank_*`, `boruta_decision_*`, all with the `_celldmc` suffix.
- `FIGURE/`: empty; no figure has been made for this design. Its diagnostic results are pipeline p8 in `../10_DIAGNOSTIC_CLASSIFICATION`.

## Dependencies

Reads `data/processed/beta_raw.rds`, the train/test split and the CellDMC candidate pools from `02_CELLTYPE_DECONVOLUTION`
(`05_celldmc_candidate_pool.R`). Other stages read these tables through `fs_tab("<file name>")` (`UTILITIES/SCRIPT/config.R`);
file names containing `celldmc` resolve here.

Run from the repository root with `export METH_ROOT="$PWD"`.
