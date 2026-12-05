# Diagnostic classification: scripts

Sixteen R scripts and one shell script in three steps. Run everything from the repository root with
`export METH_ROOT="$PWD"`; `make classify` runs the core models end to end.

```
data_prep/        training and external cohorts as beta matrices
models/           one runner that fits and evaluates every model
figures_tables/   figures and tables, drawn from the saved model results
```

Stages 01 to 09 must have run first (sample split, cell-type adjustment, feature-selection tables, MR, DMP and DMR tables).

## 1. data_prep (run once)

| Order | Script | Produces |
|---|---|---|
| 1 | `02_process_internal_gse42861_frozen.R` | GSE42861 (training cohort) beta matrix for the panel CpGs |
| 2 | `03_celltype_adjust_internal.R` | the same matrix adjusted for granulocyte fraction |
| 3 | `32_process_external_gse111942_fullbeta.R` | GSE111942 (female PBMC), all probes |
| 4 | `15_process_external_emtab6988_male.R` | E-MTAB-6988 (whole-blood twins): sample and family sex table, male subset |
| 5 | `26_process_external_emtab6988_female.R` | E-MTAB-6988 female subset (reads the sex table written by 15) |
| 6 | `19_process_external_emtab6988_male_fullbeta.R` | E-MTAB-6988 male, all probes |
| 7 | `33_process_external_emtab6988_female_fullbeta.R` | E-MTAB-6988 female, all probes |

Outputs go to `data/processed/`. The models read the two `*_fullbeta.rds` files of each external cohort and the adjusted GSE42861 file.

## 2. models

`models/52_panel_eval.R <pipeline> <stratum>` is the only script that fits models. For each CpG set it runs the same protocol:
six algorithms (random forest, SVM, XGBoost, ANN, k-NN, logistic regression), 10-fold x 5-repeat nested cross-validation on the whole
stratum, fit on the training fold and score on the 30% hold-out fold, refit on the whole stratum and score on GSE111942 and E-MTAB-6988,
plus the single-CpG AUC of every panel CpG. It writes `data/processed/diag_pred_<pipeline>_<stratum>.rds` and
`TABLE/diag_auc_<pipeline>_<stratum>.csv` and `TABLE/diag_cpg_auc_<pipeline>_<stratum>.csv`.

`models/52_run_all.sh [core | lbr | pipeline:stratum ...]` runs the whole set, two at a time, and skips a model that already has a saved result.

| Pipeline | CpG set | Feature-selection design |
|---|---|---|
| p1 | module x DMR pool, majority vote (at least 2 of 3 selectors) | LASSO, random forest, SVM-RFE |
| p10 | module x DMR pool, all three selectors | LASSO, random forest, SVM-RFE |
| p9 | Mendelian-randomisation CpGs (FDR < 0.05) | none |
| p5 | 16 sex x RA interaction CpGs | none |
| p7 | 17 combined-model SV-adjusted DMP CpGs | none |
| p11 | module x DMR pool, majority vote | LASSO, Boruta, RFE (`lbr`) |
| p12 | module x DMR pool, all three selectors | LASSO, Boruta, RFE (`lbr`) |
| p13, p14, p15 | LASSO only, Boruta only, RFE only | LASSO, Boruta, RFE (`lbr`) |

`core` = p1, p5, p7, p9, p10 (needs stages 01-09a). `lbr` = p11-p15 (also needs the 09b feature-selection tables).

## 3. figures_tables

| Script | Makes |
|---|---|
| `55_feature_selection_composites.R` | `FIGURE/1_LASSO_SVM_RF_selection/`; `TABLE/Figure1_*_panel_cpgs.csv` |
| `53_diagnostic_composites.R` | `FIGURE/2_modDMR_venn_ROC/` (p10; male shows the p1 majority panel), `3_MR_CpGs/` (p9), `4_interaction_CpGs/` (p5), `5_SV_DMP_CpGs/` (p7); with `lbr`-model arguments, `6_modDMR_LBR/2_venn_ROC/`, `FEMALE/`, `MALE/` |
| `58_lbr_selection_composites.R` | `FIGURE/6_modDMR_LBR/1_selection/` |
| `56_three_figure_sets_tables.R` | `TABLE/three_sets_*` (summary of folders 2 to 4) |
| `57_consensus_panel_table.R` | `TABLE/consensus_panel_*` (summary of folder 2) |
| `59_lbr_design_tables.R` | `TABLE/6_modDMR_LBR/` |
| `60_lbr_female_five_panels_xlsx.R`, `61_lbr_male_five_panels_xlsx.R` | `FIGURE/6_modDMR_LBR/FEMALE/` and `MALE/` AUC workbooks |

Run 55 before 56 and 57, which read its panel tables. `53_diagnostic_composites.R` takes optional pipeline numbers
(`53_diagnostic_composites.R 5 7 9 10`) or figure file names to draw a subset.

## Where the rest went

Earlier versions of these analyses (a separate script per sex, per design and per external cohort, 44 scripts in total) were replaced by
`52_panel_eval.R` and removed. When it was introduced, `52_panel_eval.R` re-derived the saved results of those scripts and logged the
maximum difference (`results/logs/10_52_*.log`, lines starting `CHECK`; 0.0000 for nested-CV and external AUCs, at most 0.0035 for the
internal test).
