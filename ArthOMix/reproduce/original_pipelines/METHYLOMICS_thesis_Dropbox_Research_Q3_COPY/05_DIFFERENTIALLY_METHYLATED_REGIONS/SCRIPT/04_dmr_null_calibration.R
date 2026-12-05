#!/usr/bin/env Rscript
# 04_dmr_null_calibration.R -- permutation null for the two DMR procedures in
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(limma); library(sva); library(bacon); library(matrixStats)
  library(dmrff); library(DMRcate); library(ChAMPdata); library(GenomicRanges)
})
set.seed(PARAM$seed)
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
options(mc.cores = min(4, PARAM$cores))
N_PERM <- as.integer(commandArgs(trailingOnly = TRUE)[1]); if (is.na(N_PERM)) N_PERM <- 5L

DIR$tab <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE")
out_csv <- file.path(DIR$tab, "dmr_null_calibration.csv")

## ---- load; same sample filters as 03/04 ----------------------------------------
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
dmp   <- readRDS(F$dmp_sva_rds)
celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke][gsm %in% train_gsms()]
beta  <- beta[, pheno$gsm]
pheno[, group   := factor(group, levels = c("Control", "RA"))]
pheno[, smoking := factor(smoking)]
adj_ct <- setdiff(celltypes, names(which.max(sapply(celltypes, function(ct) mean(pheno[[ct]])))))

data("probe.features", package = "ChAMPdata", envir = environment())
pf  <- get("probe.features")
pos <- data.table(cpg = rownames(pf), chr = paste0("chr", pf$CHR), pos = pf$MAPINFO)
pos <- pos[cpg %in% rownames(beta) & !is.na(pos)]
ord <- base::order(pos[["chr"]], pos[["pos"]]); pos <- pos[ord]   # dmrff's own ordering (order computed outside [ ]: inside, `pos` is the column)

## ---- the two procedures, given per-CpG statistics -------------------------------
proc_01 <- function(d) {            # 01_dmr_sexstratified.R, sections 2-4
  gr <- GRanges(d$chr, IRanges(d$pos, d$pos), stat = d$t, rawpval = d$p_bacon, diff = d$dbeta,
                ind.fdr = p.adjust(d$p_bacon, "BH"), is.sig = d$p_bacon < 0.05)
  names(gr) <- d$cpg
  r <- suppressMessages(dmrcate(new("CpGannotated", ranges = gr), lambda = 1000, C = 2))
  c(n_regions = length(r@coord), n_sig = sum(p.adjust(r@Stouffer, "BH") < 0.05))
}
proc_03 <- function(d, res) {       # 03_dmrff_sexstratified.R
  o <- dmrff(estimate = d$estimate, se = d$se, p.value = d$p_bacon, methylation = res[d$cpg, , drop = FALSE],
             chr = d$chr, pos = d$pos, maxgap = 500, p.cutoff = 0.05, verbose = FALSE)
  if (is.null(o)) return(c(n_regions = 0, n_bonf = 0, n_fdr = 0))
  q <- p.adjust(o$p.value, method = "BH", n = o$number.tests[1])
  c(n_regions = sum(o$n >= 2), n_bonf = sum(o$n >= 2 & o$p.adjust < 0.05), n_fdr = sum(o$n >= 2 & q < 0.05))
}

results <- list()
for (sex_lvl in c("M", "F")) {      # male first: smaller, so the first rows arrive sooner
  idx <- which(pheno$sex == sex_lvl)
  ph  <- droplevels(pheno[idx])
  Ms  <- pmin(pmax(beta[, idx], 1e-6), 1 - 1e-6); Ms <- log2(Ms / (1 - Ms)); gc()
  mod  <- model.matrix(as.formula(paste("~ group + age + smoking +", paste(adj_ct, collapse = " + "))), data = ph)
  mod0 <- mod[, colnames(mod) != "groupRA", drop = FALSE]
  n_sv <- if (sex_lvl == "F") dmp$n_sv_female else dmp$n_sv_male
  topv <- order(matrixStats::rowVars(Ms), decreasing = TRUE)[1:20000]
  sv <- sva::sva(Ms[topv, ], mod = mod, mod0 = mod0, n.sv = n_sv, method = "irw", B = 5)$sv
  colnames(sv) <- paste0("SV", seq_len(ncol(sv)))
  Ms <- Ms[pos$cpg, ]

  shuffles <- replicate(N_PERM, sample(nrow(ph)), simplify = FALSE)
  stopifnot(!anyDuplicated(shuffles))
  for (b in seq_len(N_PERM)) {
    g <- ph$group[shuffles[[b]]]                            # shuffled label
    design <- cbind(`(Intercept)` = 1, groupRA = as.numeric(g == "RA"), mod0[, -1, drop = FALSE], sv)
    fit <- lmFit(Ms, design); eb <- eBayes(fit)
    res <- Ms - fit$coefficients %*% t(design)
    tstat <- eb$t[, "groupRA"]
    bc <- bacon(teststatistics = tstat, verbose = FALSE)
    bias <- as.numeric(bacon::bias(bc))[1]; infl <- as.numeric(bacon::inflation(bc))[1]
    se_raw <- fit$coefficients[, "groupRA"] / tstat
    d <- data.table(pos, t = tstat, p_bacon = as.numeric(bacon::pval(bc, corrected = TRUE)),
                    estimate = fit$coefficients[, "groupRA"] - bias * se_raw, se = infl * se_raw,
                    dbeta = 0)                              # dbeta is not used by either significance call
    r1 <- proc_01(d); r3 <- proc_03(d, res)
    rm(fit, eb, res); gc()
    row <- data.table(sex = sex_lvl, perm = b, bacon_inflation = infl, seed_rate = mean(d$p_bacon < 0.05),
                      n_cpg_fdr05 = sum(p.adjust(d$p_bacon, "BH") < 0.05),
                      dmrcate01_regions = r1[["n_regions"]], dmrcate01_sig = r1[["n_sig"]],
                      dmrff_regions = r3[["n_regions"]], dmrff_sig_bonferroni = r3[["n_bonf"]], dmrff_sig_fdr = r3[["n_fdr"]])
    logmsg(paste(names(row), unlist(row), sep = "=", collapse = "  "))
    results[[length(results) + 1]] <- row
    fwrite(rbindlist(results), out_csv)                     # written after every permutation
  }
  rm(Ms); gc()
}
logmsg("DONE.")
