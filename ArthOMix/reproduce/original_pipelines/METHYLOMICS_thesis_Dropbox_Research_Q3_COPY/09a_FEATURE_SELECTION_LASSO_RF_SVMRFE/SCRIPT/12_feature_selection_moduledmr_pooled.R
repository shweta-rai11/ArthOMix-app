#!/usr/bin/env Rscript
# 12_feature_selection_moduledmr_pooled.R -- both-sex ("combined") counterpart of
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "fs_functions.R"))
suppressMessages(library(ChAMPdata))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "09a_FEATURE_SELECTION_LASSO_RF_SVMRFE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
CONV_TAB <- file.path(ROOT, "07_MODULE_DMR_CONVERGENCE", "TABLE")
SFX <- "pooled_moduledmr"

log("loading beta_raw.rds (once, both sexes)")
beta <- readRDS(F$beta_rds)
pheno <- load_pheno_fs()

split_dt <- rbind(as.data.table(readRDS(F$split_female_rds)), as.data.table(readRDS(F$split_male_rds)))
ph <- droplevels(pheno[split_dt[fold == "train"], on = "gsm"])
log(sprintf("pooled training fold n=%d (%s); sex %s", nrow(ph), paste(names(table(ph$group)), table(ph$group), sep = "=", collapse = ", "),
            paste(names(table(ph$sex)), table(ph$sex), sep = "=", collapse = ", ")))

cf <- fread(file.path(CONV_TAB, "blue_module_x_dmr_common_probes_female.csv"))$cpg
cm <- fread(file.path(CONV_TAB, "darkgrey_module_x_dmr_common_probes_male.csv"))$cpg
pool <- data.table(cpg = union(cf, cm))[, `:=`(in_female_pool = cpg %in% cf, in_male_pool = cpg %in% cm)]
stopifnot(nrow(pool) == length(cf) + length(cm) - length(intersect(cf, cm)))
log(sprintf("candidate pool: %d female + %d male - %d shared = %d unique CpGs", length(cf), length(cm), length(intersect(cf, cm)), nrow(pool)))
fwrite(pool, file.path(DIR$tab, "moduledmr_pooled_candidate_pool.csv"))
cpgs <- pool$cpg[pool$cpg %in% rownames(beta)]
log(sprintf("%d of %d present in the beta matrix", length(cpgs), nrow(pool)))

X <- build_feature_matrix(beta, ph, cpgs, extra = "sex"); y <- ph$group
log(sprintf("feature matrix %d x %d", nrow(X), ncol(X)))

las <- sel_lasso(X, y, repeats = 100, freq_cut = 0.5, seed = PARAM$seed)
fwrite(las$freq, file.path(DIR$tab, sprintf("lasso_selection_frequency_%s.csv", SFX)))
log(sprintf("LASSO selected %d/%d (frequency >= 50%% over 100 repeats, lambda.min)", length(las$selected), ncol(X)))

rf <- sel_rf(X, y, ntree = 1000, seed = PARAM$seed, tune = TRUE)
fwrite(rf$importance, file.path(DIR$tab, sprintf("rf_importance_%s.csv", SFX)))
log(sprintf("RF selected %d/%d (Gini > mean %.3f; tuned mtry=%d; OOB=%.3f)", length(rf$selected), ncol(X), rf$gini_cut, rf$mtry, rf$oob))

sv <- sel_svmrfe(X, y, seed = PARAM$seed, tune = TRUE)
fwrite(data.table(rank = seq_along(sv$rank), cpg = sv$rank, cv_error_at_k = sv$curve$err), file.path(DIR$tab, sprintf("svmrfe_rank_%s.csv", SFX)))
log(sprintf("SVM-RFE selected %d/%d (tuned cost=%s; CV-optimal size %d, error %.3f)", length(sv$selected), ncol(X), sv$cost, sv$curve$best, sv$curve$besterr))

votes <- vote_table(las$selected, rf$selected, sv$selected)
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
votes[, gene := ifelse(is.na(pf[votes$cpg, "gene"]) | pf[votes$cpg, "gene"] == "", "", as.character(pf[votes$cpg, "gene"]))]
setorder(votes, -n_votes, cpg)
fwrite(votes, file.path(DIR$tab, sprintf("ensemble_votes_%s.csv", SFX)))
fwrite(votes[n_votes == 3, .(cpg)], file.path(DIR$tab, sprintf("consensus_features_%s.csv", SFX)))
summ <- data.table(method = c("LASSO", "RandomForest", "SVM-RFE", "Majority (>=2 of 3)", "Consensus (all three)"),
                   n_selected = c(length(las$selected), length(rf$selected), length(sv$selected), sum(votes$n_votes >= 2), sum(votes$n_votes == 3)),
                   n_input = ncol(X), n_train = nrow(X))
fwrite(summ, file.path(DIR$tab, sprintf("feature_selection_summary_%s.csv", SFX)))
log(sprintf("pooled module x DMR majority panel = %d CpGs | consensus = %d", sum(votes$n_votes >= 2), sum(votes$n_votes == 3)))
saveRDS(list(lasso = las, rf = list(selected = rf$selected, importance = rf$importance, mtry = rf$mtry, oob = rf$oob), svm = sv, votes = votes, cpgs = cpgs, train_gsm = ph$gsm),
        file.path(DIR$proc, sprintf("fs_objects_%s.rds", SFX)))

majority <- votes[n_votes >= 2, cpg]
set.seed(PARAM$seed + 1)
cv <- cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 10, type.measure = "deviance")
fwrite(data.table(log_lambda = base::log(cv$lambda), deviance = cv$cvm, cvsd = cv$cvsd, nzero = cv$nzero,
                  is_lambda_min = cv$lambda == cv$lambda.min, is_lambda_1se = cv$lambda == cv$lambda.1se),
       file.path(DIR$tab, sprintf("lasso_cv_curve_%s.csv", SFX)))
bp <- as.matrix(cv$glmnet.fit$beta); ll <- base::log(cv$glmnet.fit$lambda)
path <- data.table(cpg = rep(rownames(bp), times = ncol(bp)), log_lambda = rep(ll, each = nrow(bp)), coef = as.vector(bp))
fwrite(path[coef != 0 | cpg %in% votes[in_LASSO == TRUE, cpg]], file.path(DIR$tab, sprintf("lasso_path_%s.csv", SFX)))
log(sprintf("LASSO representative fit: lambda.min %.4f (%d nonzero)", cv$lambda.min, cv$nzero[cv$lambda == cv$lambda.min]))

set.seed(PARAM$seed)
rfp <- randomForest(X[, majority, drop = FALSE], y, importance = TRUE, ntree = 500)
fwrite(data.table(trees = seq_len(nrow(rfp$err.rate)), OOB = rfp$err.rate[, "OOB"], Control = rfp$err.rate[, "Control"], RA = rfp$err.rate[, "RA"]),
       file.path(DIR$tab, sprintf("rf_oob_curve_%s.csv", SFX)))
fwrite(as.data.table(importance(rfp), keep.rownames = "cpg")[order(-MeanDecreaseGini)], file.path(DIR$tab, sprintf("rf_panel_importance_%s.csv", SFX)))
log(sprintf("forest on the %d-CpG panel: OOB %.3f", length(majority), rfp$err.rate[nrow(rfp$err.rate), "OOB"]))
log("DONE")
