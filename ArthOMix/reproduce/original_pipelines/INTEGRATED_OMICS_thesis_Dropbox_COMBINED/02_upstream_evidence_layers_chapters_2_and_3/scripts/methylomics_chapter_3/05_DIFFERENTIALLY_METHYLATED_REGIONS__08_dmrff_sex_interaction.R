#!/usr/bin/env Rscript
# 08_dmrff_sex_interaction.R -- region-level sex x group interaction: does the
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(limma); library(sva); library(matrixStats); library(dmrff); library(ChAMPdata)
})
set.seed(PARAM$seed)
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
options(mc.cores = min(4, PARAM$cores))
DIR$tab <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE")
ALPHA <- 0.05; COEF <- "groupRA:sexM"

## ---- 1. pooled training fold, as in the CpG-level interaction models ---------------
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
pheno <- pheno[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))][gsm %in% train_gsms()]
pheno[, group := factor(group, levels = c("Control", "RA"))][, sex := factor(sex, levels = c("F", "M"))][, smoking := factor(smoking)]
adj_ct <- setdiff(celltypes, names(which.max(sapply(celltypes, function(ct) mean(pheno[[ct]])))))
M <- pmin(pmax(beta[, pheno$gsm], 1e-6), 1 - 1e-6); M <- log2(M / (1 - M))
isF <- pheno$sex == "F"; isRA <- pheno$group == "RA"
dbeta <- data.table(cpg = rownames(beta),
                    dbeta_female = rowMeans(beta[, pheno$gsm[isF & isRA]])  - rowMeans(beta[, pheno$gsm[isF & !isRA]]),
                    dbeta_male   = rowMeans(beta[, pheno$gsm[!isF & isRA]]) - rowMeans(beta[, pheno$gsm[!isF & !isRA]]))
rm(beta); gc()
logmsg(sprintf("pooled training fold: %d samples (%d F, %d M)", nrow(pheno), sum(isF), sum(!isF)))

data("probe.features", package = "ChAMPdata", envir = environment())
pf  <- get("probe.features")
pos <- data.table(cpg = rownames(pf), chr = paste0("chr", pf$CHR), pos = pf$MAPINFO, gene = as.character(pf$gene))
pos <- pos[cpg %in% rownames(M) & !is.na(pos)]
strat <- readRDS(F$dmp_sva_rds)   # per-sex SVA-adjusted t, to describe each region within sex
tF <- setNames(strat$female$t, strat$female$cpg); tM <- setNames(strat$male$t, strat$male$cpg)
dmrs9 <- rbind(cbind(stratum = "Female", fread(file.path(DIR$tab, "dmrff_female_significant.csv"))),
               cbind(stratum = "Male",   fread(file.path(DIR$tab, "dmrff_male_significant.csv"))), fill = TRUE)

mod  <- model.matrix(as.formula(paste("~ group * sex + age + smoking +", paste(adj_ct, collapse = " + "))), data = pheno)
mod0 <- model.matrix(as.formula(paste("~ sex + age + smoking +", paste(adj_ct, collapse = " + "))), data = pheno)

## ---- 2. one model: refit, verify, bacon map, dmrff ---------------------------------------
run_model <- function(tag, design, saved) {
  fit <- lmFit(M, design); eb <- eBayes(fit)
  t_new <- eb$t[saved$cpg, COEF]
  logmsg(sprintf("%s: refit vs saved moderated t of the interaction term: max |diff| = %.2e", tag, max(abs(t_new - saved$t))))
  stopifnot(max(abs(t_new - saved$t)) < 1e-6)
  res <- M - fit$coefficients %*% t(design)

  z_abs <- qnorm(saved$p_bacon / 2, lower.tail = FALSE); far <- abs(saved$t) > 3 & is.finite(z_abs)
  lin <- lm(I(sign(saved$t[far]) * z_abs[far]) ~ saved$t[far]); stopifnot(max(abs(residuals(lin))) < 1e-6)
  infl <- 1 / unname(coef(lin)[2]); bias <- -unname(coef(lin)[1]) * infl
  logmsg(sprintf("%s: bacon map: bias = %.4f, inflation = %.4f", tag, bias, infl))

  d <- merge(data.table(cpg = saved$cpg, logFC = fit$coefficients[saved$cpg, COEF], t = saved$t, p_bacon = saved$p_bacon), pos, by = "cpg")
  d[, se_raw := logFC / t][, `:=`(estimate = logFC - bias * se_raw, se = infl * se_raw)]
  d <- merge(d, dbeta, by = "cpg"); d <- d[base::order(d$chr, d$pos)]
  rm(fit, eb); gc()
  res <- res[d$cpg, , drop = FALSE]; gc()
  out <- as.data.table(dmrff(estimate = d$estimate, se = d$se, p.value = d$p_bacon, methylation = res, chr = d$chr, pos = d$pos,
                             maxgap = 500, p.cutoff = 0.05, verbose = FALSE))
  stopifnot(identical(d$pos[out$start.idx], out$start))
  ann <- out[, { k <- start.idx:end.idx; g <- unique(d$gene[k]); g <- g[!is.na(g) & g != ""]
    .(cpgs = paste(d$cpg[k], collapse = ";"), genes = paste(g, collapse = ";"), min_cpg_p = min(d$p_bacon[k]),
      dbeta_female = mean(d$dbeta_female[k]), dbeta_male = mean(d$dbeta_male[k]),
      mean_t_female = mean(tF[d$cpg[k]]), mean_t_male = mean(tM[d$cpg[k]])) }, by = seq_len(nrow(out))]
  out <- cbind(out, ann[, -"seq_len"])
  out[, q_bh_alltests := p.adjust(p.value, "BH", n = number.tests[1])][, model := tag]
  setnames(out, c("n", "p.value", "p.adjust"), c("n_cpgs", "p_region", "p_bonferroni"))

  # the nine stratified DMRs, tested for a sex difference without any search
  nine <- as.data.table(dmrff.stats(data.frame(chr = dmrs9$chr, start = dmrs9$start, end = dmrs9$end), estimate = d$estimate, se = d$se,
                                    methylation = res, chr = d$chr, pos = d$pos, verbose = FALSE))
  nine <- cbind(dmrs9[, .(stratum, gene = sub(";.*$", "", genes), n_cpgs, z_stratified = z)],
                nine[, .(z_interaction = z, p_interaction = p.value)])[, model := tag]
  nine[, p_interaction_bonferroni9 := pmin(1, p_interaction * .N)]
  out[, c("start.idx", "end.idx", "start.orig", "end.orig", "B", "S", "estimate", "se", "z.orig", "p.orig") := NULL]
  setorder(out, p_region)
  list(regions = out[n_cpgs >= 2], nine = nine, n_nominal = sum(d$p_bacon < 0.05), n_cpg_fdr = sum(p.adjust(d$p_bacon, "BH") < 0.05))
}

## ---- 3. the two models -----------------------------------------------------------------------
saved_noSV <- fread(file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE", "interaction_dmp_full.csv"))[, .(cpg, t, p_bacon)]
r_noSV <- run_model("noSV", mod, saved_noSV)

n_sv <- fread(file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "dmp_interaction_sva_calibration_stats.csv"))$n_sv
logmsg(sprintf("re-estimating the %d surrogate variables of the SVA interaction model (irw, n.sv fixed)", n_sv))
topv <- order(matrixStats::rowVars(M), decreasing = TRUE)[1:20000]
sv <- sva::sva(M[topv, ], mod = mod, mod0 = mod0, n.sv = n_sv, method = "irw", B = 5)$sv
colnames(sv) <- paste0("SV", seq_len(ncol(sv)))
saved_SVA <- fread(file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "dmp_interaction_sva_full.csv"))[, .(cpg, t, p_bacon)]
r_SVA <- run_model("SVA", cbind(mod, sv), saved_SVA)

## ---- 4. save ---------------------------------------------------------------------------------------
summ <- rbindlist(lapply(list(r_noSV, r_SVA), function(r) { x <- r$regions
  data.table(model = x$model[1], n = nrow(pheno), n_cpg_fdr05 = r$n_cpg_fdr, n_cpgs_nominal = r$n_nominal, n_candidate_regions = nrow(x),
             n_tests = x$number.tests[1], n_regions_fdr05 = sum(x$q_bh_alltests < ALPHA), n_regions_bonferroni = sum(x$p_bonferroni < ALPHA),
             n_regions_p1e3 = sum(x$p_region < 1e-3), min_region_p = min(x$p_region), min_region_q = min(x$q_bh_alltests)) }))
print(summ)
for (r in list(r_noSV, r_SVA)) { tag <- r$regions$model[1]
  fwrite(r$regions, file.path(DIR$tab, sprintf("dmrff_interaction_%s_full.csv", tag)))
  fwrite(r$regions[q_bh_alltests < ALPHA], file.path(DIR$tab, sprintf("dmrff_interaction_%s_significant.csv", tag)))
  cat("\n==", tag, ": ten strongest interaction regions\n")
  print(r$regions[1:10, .(chr, start, end, n_cpgs, gene = sub(";.*$", "", genes), z = round(z, 2), p_region = signif(p_region, 3), p_bonf = signif(p_bonferroni, 3),
                          q = signif(q_bh_alltests, 3), dbeta_F = round(dbeta_female, 4), dbeta_M = round(dbeta_male, 4), t_F = round(mean_t_female, 2), t_M = round(mean_t_male, 2))]) }
nine <- rbind(r_noSV$nine, r_SVA$nine); print(nine)
fwrite(summ, file.path(DIR$tab, "dmrff_interaction_summary.csv"))
fwrite(nine, file.path(DIR$tab, "dmrff_interaction_at_stratified_dmrs.csv"))
logmsg("DONE.")
