#!/usr/bin/env Rscript
# panel_eval_helpers.R -- panel definitions and data loaders for the eight

PIPE_STRATA <- list(p1 = c("female", "male", "pooled"), p2 = c("female", "male"), p3 = c("female", "male"), p4 = c("female", "male"),
                    p5 = c("female", "male", "pooled"), p6 = "female", p7 = "pooled", p8 = c("female", "male"), p9 = c("female", "male", "pooled"), p10 = c("female", "pooled"),
                    p11 = c("female", "male", "pooled"), p12 = c("female", "pooled"),
                    p13 = "female", p14 = c("female", "male"), p15 = c("female", "male"))
PIPE_SOURCE <- c(p1 = "beta_raw", p2 = "frozen", p3 = "beta_raw", p4 = "beta_raw", p5 = "beta_raw", p6 = "beta_raw", p7 = "beta_raw", p8 = "beta_raw", p9 = "beta_raw", p10 = "beta_raw", p11 = "beta_raw", p12 = "beta_raw", p13 = "beta_raw", p14 = "beta_raw", p15 = "beta_raw")

get_panel <- function(pipe, stratum) {
  ft <- function(...) file.path(ROOT, ...)
  switch(pipe,
    p1 = fread(fs_tab(sprintf("ensemble_votes_%s_moduledmr.csv", stratum)))[n_votes >= 2, cpg],
    p2 = fread(fs_tab(sprintf("ensemble_votes_%s.csv", stratum)))[n_votes >= 2, cpg],
    p3 = fread(ft("03_DIFFERENTIAL_METHYLATION", "TABLE", "gene_panel_interaction.csv"))$cpg,
    p5 = { g <- fread(ft("03_DIFFERENTIAL_METHYLATION", "TABLE", "gene_panel_interaction.csv")); if (stratum == "pooled") g$cpg else g[dominant_sex == c(female = "F", male = "M")[[stratum]], cpg] },
    p9 = { mr <- function(s) fread(ft("08_MENDELIAN_RANDOMISATION", "TABLE", sprintf("MR_causal_FDR_%s.csv", s)))[FDR_stratum < 0.05, cpg]
           if (stratum == "pooled") union(mr("female"), mr("male")) else mr(stratum) },
    p4 = { d <- fread(ft("05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", "dmrff_combined_significant.csv")); unique(unlist(strsplit(d$cpgs, ";"))) },
    p6 = fread(ft("04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "gene_panel_female.csv"))$cpg,
    p7 = fread(ft("04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "DMP_COMBINED_SVA.csv"))$probe_id,
    p8 = fread(fs_tab(sprintf("ensemble_votes_%s_celldmc.csv", stratum)))[n_votes >= 3, cpg],
    p10 = fread(fs_tab(sprintf("ensemble_votes_%s_moduledmr.csv", stratum)))[n_votes == 3, cpg],
    p11 = fread(fs_tab(sprintf("ensemble_votes_%s_lbr_moduledmr.csv", stratum)))[n_votes >= 2, cpg],
    p12 = fread(fs_tab(sprintf("ensemble_votes_%s_lbr_moduledmr.csv", stratum)))[n_votes == 3, cpg],
    p13 = fread(fs_tab(sprintf("ensemble_votes_%s_lbr_moduledmr.csv", stratum)))[in_LASSO == TRUE, cpg],
    p14 = fread(fs_tab(sprintf("ensemble_votes_%s_lbr_moduledmr.csv", stratum)))[in_Boruta == TRUE, cpg],
    p15 = fread(fs_tab(sprintf("ensemble_votes_%s_lbr_moduledmr.csv", stratum)))[in_RFE == TRUE, cpg],
    stop("unknown pipeline ", pipe))
}

load_internal_stratum <- function(cpg_set, stratum, source = "beta_raw") {
  pheno_ct <- as.data.table(if (source == "frozen") readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))$pheno else readRDS(F$pheno_celltype_rds))
  keep_smoke <- !is.na(pheno_ct$smoking) & !(pheno_ct$smoking %in% c("", "na", "NA", "N/A", "n/a"))
  pheno_ct <- pheno_ct[keep_smoke]; pheno_ct[, group := factor(group, levels = c("Control", "RA"))]
  ph <- if (stratum == "pooled") copy(pheno_ct) else droplevels(pheno_ct[sex == c(female = "F", male = "M")[[stratum]]])
  eps <- 1e-6
  if (source == "frozen") {
    b <- readRDS(file.path(DIR$proc, "gse42861_internal_panel_celltype_adjusted.rds"))$beta
    stopifnot(all(cpg_set %in% rownames(b)))
    present <- cpg_set; bc <- pmin(pmax(b[present, ph$gsm, drop = FALSE], eps), 1 - eps)
    M_adj <- log2(bc / (1 - bc))
  } else {
    b <- readRDS(F$beta_rds)
    present <- intersect(cpg_set, rownames(b))
    bc <- pmin(pmax(b[present, ph$gsm, drop = FALSE], eps), 1 - eps)
    rm(b); invisible(gc())
    M <- log2(bc / (1 - bc)); M_adj <- M
    for (i in seq_len(nrow(M))) {
      cf <- coef(lm(M[i, ] ~ ph$Neutro + ph$Eosino))
      M_adj[i, ] <- M[i, ] - cf[2] * ph$Neutro - cf[3] * ph$Eosino
    }
  }
  sp <- rbind(as.data.table(readRDS(F$split_female_rds)), as.data.table(readRDS(F$split_male_rds)))
  fold <- sp$fold[match(ph$gsm, sp$gsm)]; stopifnot(!anyNA(fold))
  list(M_adj = M_adj, present = present, ph = ph, train_idx = which(fold == "train"))
}

external_sets <- function(stratum, panel) {
  eps <- 1e-6
  mk <- function(beta, group, fam, sex) {
    present <- intersect(panel, rownames(beta))
    b <- pmin(pmax(beta[present, , drop = FALSE], eps), 1 - eps)
    M <- matrix(NA_real_, nrow = length(panel), ncol = ncol(b), dimnames = list(panel, colnames(b)))
    M[present, ] <- log2(b / (1 - b))
    list(M = M, y = as.character(group), fam = fam, sex = sex, missing = setdiff(panel, present))
  }
  out <- list()
  if (stratum %in% c("female", "pooled")) {
    g <- readRDS(file.path(DIR$proc, "gse111942_external_fullbeta.rds"))
    out[["GSE111942"]] <- mk(g$beta, g$pheno$group, NULL, rep("F", ncol(g$beta)))
  }
  em_f <- if (stratum %in% c("female", "pooled")) readRDS(file.path(DIR$proc, "emtab6988_external_female_fullbeta.rds"))
  em_m <- if (stratum %in% c("male", "pooled")) readRDS(file.path(DIR$proc, "emtab6988_external_male_fullbeta.rds"))
  parts <- Filter(Negate(is.null), list(em_f, em_m))
  present_rows <- Reduce(intersect, lapply(parts, function(e) rownames(e$beta)))
  beta <- do.call(cbind, lapply(parts, function(e) e$beta[present_rows, , drop = FALSE]))
  ph <- rbindlist(lapply(parts, function(e) as.data.table(e$pheno)[, .(group, family_id, sex_km)]))
  out[["E-MTAB-6988"]] <- mk(beta, ph$group, as.character(ph$family_id), ph$sex_km)
  out
}

univariate_auc <- function(x, y, dir) {
  ok <- !is.na(x)
  if (!any(ok) || length(unique(y[ok])) < 2) return(NA_real_)
  as.numeric(pROC::auc(pROC::roc(factor(y[ok], levels = c("Control", "RA")), dir * x[ok], levels = c("Control", "RA"), direction = "<", quiet = TRUE)))
}
