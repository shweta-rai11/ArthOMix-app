#!/usr/bin/env Rscript
# 14_feature_selection_lbr_moduledmr_pooled.R -- both-sex ("combined") counterpart of
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
source(file.path(ROOT, "UTILITIES", "SCRIPT", "fs_functions.R"))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
DIR$tab <- file.path(ROOT, "09b_FEATURE_SELECTION_LASSO_BORUTA_RFE", "TABLE")
SFX <- "pooled_lbr_moduledmr"

log("loading beta_raw.rds (once, both sexes)")
beta <- readRDS(F$beta_rds)
pheno <- load_pheno_fs()

split_dt <- rbind(as.data.table(readRDS(F$split_female_rds)), as.data.table(readRDS(F$split_male_rds)))
ph <- droplevels(pheno[split_dt[fold == "train"], on = "gsm"])
log(sprintf("pooled training fold n=%d (%s); sex %s", nrow(ph), paste(names(table(ph$group)), table(ph$group), sep = "=", collapse = ", "),
            paste(names(table(ph$sex)), table(ph$sex), sep = "=", collapse = ", ")))

pool <- fread(fs_tab("moduledmr_pooled_candidate_pool.csv"))
cpgs <- pool$cpg[pool$cpg %in% rownames(beta)]
log(sprintf("candidate pool: %d unique module x DMR CpGs, %d present in the beta matrix", nrow(pool), length(cpgs)))
X <- build_feature_matrix(beta, ph, cpgs, extra = "sex"); y <- ph$group
log(sprintf("feature matrix %d x %d", nrow(X), ncol(X)))

las <- sel_lasso(X, y, repeats = 100, freq_cut = 0.5, seed = PARAM$seed)
fwrite(las$freq, file.path(DIR$tab, sprintf("lasso_selection_frequency_%s.csv", SFX)))
log(sprintf("LASSO selected %d/%d (frequency >= 50%% over 100 repeats, lambda.min)", length(las$selected), ncol(X)))
old <- fread(fs_tab("lasso_selection_frequency_pooled_moduledmr.csv"))
stopifnot("LASSO frequencies differ from the LASSO/RF/SVM-RFE design's pooled run" = isTRUE(all.equal(las$freq[order(cpg)], old[order(cpg)])))
log("CHECK LASSO selection frequencies identical to lasso_selection_frequency_pooled_moduledmr.csv")

bo <- sel_boruta(X, y, seed = PARAM$seed)
fwrite(bo$decision, file.path(DIR$tab, sprintf("boruta_decision_%s.csv", SFX)))
fwrite(as.data.table(Boruta::attStats(bo$boruta), keep.rownames = "cpg")[order(-medianImp)], file.path(DIR$tab, sprintf("boruta_importance_%s.csv", SFX)))
fwrite(as.data.table(bo$boruta$ImpHistory)[, .(shadowMax, shadowMean, shadowMin)][, lapply(.SD, median, na.rm = TRUE)], file.path(DIR$tab, sprintf("boruta_shadow_%s.csv", SFX)))
log(sprintf("Boruta confirmed %d/%d (%d tentative)", length(bo$selected), ncol(X), length(bo$tentative)))

rfe_res <- sel_rfe(X, y, seed = PARAM$seed)
fwrite(rfe_res$profile, file.path(DIR$tab, sprintf("rfe_profile_%s.csv", SFX)))
vi <- caret::varImp(rfe_res$rfe)
fwrite(data.table(cpg = rownames(vi), importance = vi$Overall)[order(-importance)], file.path(DIR$tab, sprintf("rfe_importance_%s.csv", SFX)))
log(sprintf("RFE selected %d/%d (caret::rfe, RF wrapper, optimal size=%d)", length(rfe_res$selected), ncol(X), rfe_res$optsize))

votes <- vote_table_lbr(las$selected, bo$selected, rfe_res$selected)
suppressMessages(library(ChAMPdata))   ## after the RFE step, see header
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
votes[, gene := ifelse(is.na(pf[votes$cpg, "gene"]) | pf[votes$cpg, "gene"] == "", "", as.character(pf[votes$cpg, "gene"]))]
setorder(votes, -n_votes, cpg)
fwrite(votes, file.path(DIR$tab, sprintf("ensemble_votes_%s.csv", SFX)))
fwrite(votes[n_votes == 3, .(cpg)], file.path(DIR$tab, sprintf("consensus_features_%s.csv", SFX)))
summ <- data.table(method = c("LASSO", "Boruta", "RFE", "Majority (>=2 of 3)", "Consensus (all three)"),
                   n_selected = c(length(las$selected), length(bo$selected), length(rfe_res$selected), sum(votes$n_votes >= 2), sum(votes$n_votes == 3)),
                   n_input = ncol(X), n_train = nrow(X))
fwrite(summ, file.path(DIR$tab, sprintf("feature_selection_summary_%s.csv", SFX)))
log(sprintf("pooled module x DMR majority panel (LBR) = %d CpGs | consensus = %d", sum(votes$n_votes >= 2), sum(votes$n_votes == 3)))
saveRDS(list(lasso = las, boruta = list(selected = bo$selected, tentative = bo$tentative), rfe = rfe_res, votes = votes, cpgs = cpgs, train_gsm = ph$gsm),
        file.path(DIR$proc, sprintf("fs_objects_%s.rds", SFX)))
log("DONE")
