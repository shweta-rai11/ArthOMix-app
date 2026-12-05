#!/usr/bin/env Rscript
# 11_dmrff_interaction_null_calibration.R -- permutation null for the
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(limma); library(bacon); library(dmrff); library(ChAMPdata) })
set.seed(PARAM$seed)
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
options(mc.cores = min(4, PARAM$cores))
N_PERM <- as.integer(commandArgs(trailingOnly = TRUE)[1]); if (is.na(N_PERM)) N_PERM <- 10L
DIR$tab <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE")
COEF <- "groupRA:sexM"

beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
pheno <- pheno[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))][gsm %in% train_gsms()]
pheno[, group := factor(group, levels = c("Control", "RA"))][, sex := factor(sex, levels = c("F", "M"))][, smoking := factor(smoking)]
adj_ct <- setdiff(celltypes, names(which.max(sapply(celltypes, function(ct) mean(pheno[[ct]])))))
M <- pmin(pmax(beta[, pheno$gsm], 1e-6), 1 - 1e-6); M <- log2(M / (1 - M)); rm(beta); gc()

data("probe.features", package = "ChAMPdata", envir = environment())
pf  <- get("probe.features")
pos <- data.table(cpg = rownames(pf), chr = paste0("chr", pf$CHR), pos = pf$MAPINFO)
pos <- pos[cpg %in% rownames(M) & !is.na(pos)]
ord <- base::order(pos[["chr"]], pos[["pos"]]); pos <- pos[ord]
M <- M[pos$cpg, ]
isF <- pheno$sex == "F"

results <- list()
shuffles <- replicate(N_PERM, { g <- pheno$group
  g[isF]  <- sample(g[isF])    # shuffle within each sex separately, as 04 does within each stratum
  g[!isF] <- sample(g[!isF]); g }, simplify = FALSE)
stopifnot(!anyDuplicated(shuffles))
for (b in seq_len(N_PERM)) {
  g <- shuffles[[b]]
  ph <- copy(pheno)[, group := g]
  mod <- model.matrix(as.formula(paste("~ group * sex + age + smoking +", paste(adj_ct, collapse = " + "))), data = ph)
  stopifnot(COEF %in% colnames(mod))
  fit <- lmFit(M, mod); eb <- eBayes(fit)
  res <- M - fit$coefficients %*% t(mod)
  tstat <- eb$t[, COEF]
  bc <- bacon(teststatistics = tstat, verbose = FALSE)
  bias <- as.numeric(bacon::bias(bc))[1]; infl <- as.numeric(bacon::inflation(bc))[1]
  se_raw <- fit$coefficients[, COEF] / tstat
  p_bacon <- as.numeric(bacon::pval(bc, corrected = TRUE))
  d <- data.table(pos, estimate = fit$coefficients[, COEF] - bias * se_raw, se = infl * se_raw, p_bacon = p_bacon)
  o <- dmrff(estimate = d$estimate, se = d$se, p.value = d$p_bacon, methylation = res[d$cpg, , drop = FALSE],
             chr = d$chr, pos = d$pos, maxgap = 500, p.cutoff = 0.05, verbose = FALSE)
  n_cand <- if (is.null(o)) 0 else sum(o$n >= 2)
  n_sig  <- if (is.null(o) || n_cand == 0) 0 else { q <- p.adjust(o$p.value, "BH", n = o$number.tests[1]); sum(q < 0.05 & o$n >= 2) }
  # stricter variant: ranked among the n >= 2 regions only
  n_sig_regions_only <- if (is.null(o) || n_cand == 0) 0 else { q <- p.adjust(o$p.value[o$n >= 2], "BH", n = o$number.tests[1]); sum(q < 0.05) }
  n_fdr_cpg <- sum(p.adjust(d$p_bacon, "BH") < 0.05)
  row <- data.table(perm = b, bacon_inflation = infl, seed_rate = mean(d$p_bacon < 0.05), n_cpg_fdr05 = n_fdr_cpg,
                    n_candidate_regions = n_cand, n_regions_fdr05 = n_sig, n_regions_fdr05_regions_only = n_sig_regions_only,
                    min_region_p = if (n_cand == 0) NA_real_ else min(o$p.value[o$n >= 2]))
  logmsg(paste(names(row), unlist(row), sep = "=", collapse = "  "))
  results[[length(results) + 1]] <- row
  fwrite(rbindlist(results), file.path(DIR$tab, "dmrff_interaction_null_calibration.csv"))
  rm(fit, eb, res); gc()
}
logmsg("DONE.")
