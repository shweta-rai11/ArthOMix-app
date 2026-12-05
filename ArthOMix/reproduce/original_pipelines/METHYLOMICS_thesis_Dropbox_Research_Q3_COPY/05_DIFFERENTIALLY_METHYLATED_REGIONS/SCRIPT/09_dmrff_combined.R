#!/usr/bin/env Rscript
# 09_dmrff_combined.R -- region-level analysis of the COMBINED model (both
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(limma); library(sva); library(matrixStats); library(dmrff); library(ChAMPdata); library(GenomicRanges)
})
set.seed(PARAM$seed)
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
options(mc.cores = min(4, PARAM$cores))
DIR$tab <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE")
T04 <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE")
ALPHA <- 0.05; COEF <- "groupRA"

## ---- 1. pooled training fold, as in 07 --------------------------------------------------
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
pheno <- pheno[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))][gsm %in% train_gsms()]
pheno[, group := factor(group, levels = c("Control", "RA"))][, sex := factor(sex, levels = c("F", "M"))][, smoking := factor(smoking)]
adj_ct <- setdiff(celltypes, names(which.max(sapply(celltypes, function(ct) mean(pheno[[ct]])))))
M <- pmin(pmax(beta[, pheno$gsm], 1e-6), 1 - 1e-6); M <- log2(M / (1 - M))
isF <- pheno$sex == "F"; isRA <- pheno$group == "RA"
dbeta <- data.table(cpg = rownames(beta),
                    dbeta_all    = rowMeans(beta[, pheno$gsm[isRA]])        - rowMeans(beta[, pheno$gsm[!isRA]]),
                    dbeta_female = rowMeans(beta[, pheno$gsm[isF & isRA]])  - rowMeans(beta[, pheno$gsm[isF & !isRA]]),
                    dbeta_male   = rowMeans(beta[, pheno$gsm[!isF & isRA]]) - rowMeans(beta[, pheno$gsm[!isF & !isRA]]))
rm(beta); gc()

data("probe.features", package = "ChAMPdata", envir = environment())
pf  <- get("probe.features")
pos <- data.table(cpg = rownames(pf), chr = paste0("chr", pf$CHR), pos = pf$MAPINFO, gene = as.character(pf$gene),
                  feature = as.character(pf$feature), cgi = as.character(pf$cgi))
pos <- pos[cpg %in% rownames(M) & !is.na(pos)]
strat <- readRDS(F$dmp_sva_rds)
tF <- setNames(strat$female$t, strat$female$cpg); tM <- setNames(strat$male$t, strat$male$cpg)

## ---- 2. rebuild 07's model and verify -----------------------------------------------------------
mod  <- model.matrix(as.formula(paste("~ group + sex + age + smoking +", paste(adj_ct, collapse = " + "))), data = pheno)
mod0 <- model.matrix(as.formula(paste("~ sex + age + smoking +", paste(adj_ct, collapse = " + "))), data = pheno)
n_sv <- fread(file.path(T04, "dmp_combined_calibration_stats.csv"))$n_sv
logmsg(sprintf("n = %d (%d F, %d M); re-estimating 07's %d surrogate variables (irw, n.sv fixed)", nrow(pheno), sum(isF), sum(!isF), n_sv))
topv <- order(matrixStats::rowVars(M), decreasing = TRUE)[1:20000]
sv <- sva::sva(M[topv, ], mod = mod, mod0 = mod0, n.sv = n_sv, method = "irw", B = 5)$sv
colnames(sv) <- paste0("SV", seq_len(ncol(sv)))
design <- cbind(mod, sv)
saved <- fread(file.path(T04, "dmp_combined_full.csv"))[, .(cpg, t, p_bacon, fdr_bacon)]
fit <- lmFit(M, design); eb <- eBayes(fit)
dmax <- max(abs(eb$t[saved$cpg, COEF] - saved$t))
logmsg(sprintf("refit vs 07 saved moderated t: max |diff| = %.2e", dmax)); stopifnot(dmax < 1e-6)
res <- M - fit$coefficients %*% t(design)

z_abs <- qnorm(saved$p_bacon / 2, lower.tail = FALSE); far <- abs(saved$t) > 3 & is.finite(z_abs)
lin <- lm(I(sign(saved$t[far]) * z_abs[far]) ~ saved$t[far]); stopifnot(max(abs(residuals(lin))) < 1e-6)
infl <- 1 / unname(coef(lin)[2]); bias <- -unname(coef(lin)[1]) * infl
logmsg(sprintf("bacon map: bias = %.4f, inflation = %.4f", bias, infl))
d <- merge(data.table(saved, logFC = fit$coefficients[saved$cpg, COEF]), pos, by = "cpg")
d[, se_raw := logFC / t][, `:=`(estimate = logFC - bias * se_raw, se = infl * se_raw)]
d <- merge(d, dbeta, by = "cpg"); d <- d[base::order(d$chr, d$pos)]
rm(fit, eb, M); gc()
res <- res[d$cpg, , drop = FALSE]; gc()

## ---- 3. dmrff ---------------------------------------------------------------------------------------
out <- as.data.table(dmrff(estimate = d$estimate, se = d$se, p.value = d$p_bacon, methylation = res, chr = d$chr, pos = d$pos,
                           maxgap = 500, p.cutoff = 0.05, verbose = FALSE))
stopifnot(identical(d$pos[out$start.idx], out$start))
ann <- out[, { k <- start.idx:end.idx; g <- unique(d$gene[k]); g <- g[!is.na(g) & g != ""]
  .(cpgs = paste(d$cpg[k], collapse = ";"), genes = paste(g, collapse = ";"), features = paste(unique(d$feature[k]), collapse = ";"),
    cgi = paste(unique(d$cgi[k]), collapse = ";"), min_cpg_p = min(d$p_bacon[k]), min_cpg_fdr = min(d$fdr_bacon[k]),
    dbeta_all = mean(d$dbeta_all[k]), dbeta_female = mean(d$dbeta_female[k]), dbeta_male = mean(d$dbeta_male[k]),
    mean_t_female = mean(tF[d$cpg[k]]), mean_t_male = mean(tM[d$cpg[k]]),
    n_cpg_same_sign_female = sum(sign(tF[d$cpg[k]]) == sign(d$estimate[k])), n_cpg_same_sign_male = sum(sign(tM[d$cpg[k]]) == sign(d$estimate[k]))) },
  by = seq_len(nrow(out))]
out <- cbind(out, ann[, -"seq_len"])
out[, q_bh_alltests := p.adjust(p.value, "BH", n = number.tests[1])]
setnames(out, c("n", "estimate", "se", "p.value", "p.adjust"), c("n_cpgs", "estimate_M", "se_M", "p_region", "p_bonferroni"))
out[, c("start.idx", "end.idx", "start.orig", "end.orig", "B", "S", "z.orig", "p.orig") := NULL]
out <- out[n_cpgs >= 2][order(p_region)]
sig <- out[q_bh_alltests < ALPHA]

# relation to the sex-stratified analysis
to_gr <- function(x) GRanges(x$chr, IRanges(x$start, x$end))
sF <- fread(file.path(DIR$tab, "dmrff_female_significant.csv")); sM <- fread(file.path(DIR$tab, "dmrff_male_significant.csv"))
cF <- fread(file.path(DIR$tab, "dmrff_female_full.csv"));        cM <- fread(file.path(DIR$tab, "dmrff_male_full.csv"))
if (nrow(sig)) sig[, `:=`(overlaps_female_dmr = countOverlaps(to_gr(sig), to_gr(sF)) > 0, overlaps_male_dmr = countOverlaps(to_gr(sig), to_gr(sM)) > 0,
                          female_candidate_p = cF$p_region[findOverlaps(to_gr(sig), to_gr(cF), select = "first")],
                          male_candidate_p   = cM$p_region[findOverlaps(to_gr(sig), to_gr(cM), select = "first")])]
nine <- rbind(cbind(stratum = "Female", sF[, .(chr, start, end, genes)]), cbind(stratum = "Male", sM[, .(chr, start, end, genes)]))
h <- findOverlaps(to_gr(nine), to_gr(out), select = "first")
nine[, `:=`(combined_region_p = out$p_region[h], combined_q = out$q_bh_alltests[h], combined_z = out$z[h])]

summ <- data.table(model = "combined_sva", n = nrow(pheno), n_sv = n_sv, n_cpg_fdr05 = sum(d$fdr_bacon < 0.05), n_cpgs_nominal = sum(d$p_bacon < 0.05),
                   pct_nominal = round(100 * mean(d$p_bacon < 0.05), 1), n_candidate_regions = nrow(out), n_tests = out$number.tests[1],
                   n_dmr_fdr05 = nrow(sig), n_dmr_bonferroni = sum(sig$p_bonferroni < ALPHA), n_hyper = sum(sig$z > 0), n_hypo = sum(sig$z < 0),
                   n_in_mhc = sig[chr == "chr6" & end > 28477797 & start < 33448354, .N],
                   n_tier_p1e3 = sum(out$p_region < 1e-3), n_tier_hyper = sum(out$p_region < 1e-3 & out$z > 0), n_tier_hypo = sum(out$p_region < 1e-3 & out$z < 0))
print(summ); options(width = 250)
print(sig[, .(chr, start, end, n_cpgs, gene = sub(";.*$", "", genes), features, cgi, z = round(z, 2), p_region = signif(p_region, 3), p_bonf = signif(p_bonferroni, 3),
              q = signif(q_bh_alltests, 3), min_cpg_fdr = signif(min_cpg_fdr, 2), dbeta_all = round(dbeta_all, 4), t_F = round(mean_t_female, 2), t_M = round(mean_t_male, 2),
              sameF = n_cpg_same_sign_female, sameM = n_cpg_same_sign_male, ovF = overlaps_female_dmr, ovM = overlaps_male_dmr,
              candF = signif(female_candidate_p, 2), candM = signif(male_candidate_p, 2))])
print(nine)
fwrite(out, file.path(DIR$tab, "dmrff_combined_full.csv")); fwrite(sig, file.path(DIR$tab, "dmrff_combined_significant.csv"))
fwrite(summ, file.path(DIR$tab, "dmrff_combined_summary.csv")); fwrite(nine, file.path(DIR$tab, "dmrff_combined_at_stratified_dmrs.csv"))
logmsg("DONE.")
