#!/usr/bin/env Rscript
# 04_feature_selection_noMHC.R -- MHC-free sensitivity panels: identical
VARIANT <- "noMHC"
source(file.path(Sys.getenv("METH_ROOT", getwd()), "09a_FEATURE_SELECTION_LASSO_RF_SVMRFE", "SCRIPT", "01_feature_selection.R"))
