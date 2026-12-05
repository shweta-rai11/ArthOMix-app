#!/usr/bin/env Rscript
# 01_wgcna_sexstratified.R — sex-stratified weighted co-methylation network
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(WGCNA); library(ChAMPdata); library(limma); library(matrixStats)
})
options(stringsAsFactors = FALSE)
cor <- WGCNA::cor
enableWGCNAThreads(nThreads = max(1, PARAM$cores))
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
alpha <- function(col, a) { r <- col2rgb(col); rgb(r[1], r[2], r[3], a * 255, maxColorValue = 255) }

STAGE_DIR <- file.path(ROOT, "06_WGCNA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)

## ---- 1. load data + phenotype -------------------------------------------------
log("loading beta_raw.rds and pheno_celltype.rds")
beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
stopifnot(identical(colnames(beta), pheno$gsm))
keep_smoke <- !is.na(pheno$smoking) & !(pheno$smoking %in% c("", "na", "NA", "N/A", "n/a"))
pheno <- pheno[keep_smoke]
beta  <- beta[, pheno$gsm]

n1 <- nrow(pheno)
pheno <- pheno[gsm %in% train_gsms()]
beta  <- beta[, pheno$gsm]
log(sprintf("restricted to training fold: %d -> %d samples", n1, nrow(pheno)))

pheno[, group   := factor(group, levels = c("Control", "RA"))]
pheno[, sex     := factor(sex, levels = c("F", "M"))]
pheno[, smoking := factor(smoking)]
stopifnot(sum(pheno$sex == "F") + sum(pheno$sex == "M") == nrow(pheno))

celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
stopifnot(all(celltypes %in% names(pheno)))
ct_means <- sapply(celltypes, function(ct) mean(pheno[[ct]]))
ref_ct <- names(which.max(ct_means))
adj_ct <- setdiff(celltypes, ref_ct)
log(sprintf("cell-type covariates: %s used as implicit reference; adjusting for: %s", ref_ct, paste(adj_ct, collapse = ", ")))

eps <- 1e-6
beta_c <- pmin(pmax(beta, eps), 1 - eps)
M <- log2(beta_c / (1 - beta_c))
rm(beta_c); gc()

data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
gene_map <- data.table(cpg = rownames(pf), gene = pf$gene)
gene_map[gene == "", gene := NA_character_]

## ---- 2. build known-covariate-only residuals, then select top-20,000 by MAD ---
NTOP <- 20000
build_residuals <- function(sex_lvl) {
  idx <- which(pheno$sex == sex_lvl)
  ph  <- droplevels(pheno[idx])
  Ms  <- M[, idx]
  null_form <- as.formula(paste("~ age + smoking +", paste(adj_ct, collapse = " + ")))
  mod0 <- model.matrix(null_form, data = ph)
  fit0 <- limma::lmFit(Ms, mod0)
  resid_all <- Ms - fit0$coefficients %*% t(mod0)
  mad_cpg <- matrixStats::rowMads(resid_all)
  top <- order(mad_cpg, decreasing = TRUE)[1:NTOP]
  resid <- resid_all[top, ]
  log(sprintf("%s: built known-covariate-only residuals for %d probes x %d samples; selected top %d by residual MAD",
              sex_lvl, nrow(resid_all), ncol(resid_all), nrow(resid)))
  resid
}
resid_F <- build_residuals("F")
resid_M <- build_residuals("M")

## ---- 3. per-sex WGCNA ---------------------------------------------------------
run_wgcna <- function(sex_lvl, resid) {
  idx <- which(pheno$sex == sex_lvl)
  ph  <- droplevels(pheno[idx])
  stopifnot(identical(colnames(resid), ph$gsm))
  datExpr <- t(resid)   # WGCNA expects samples in rows, probes in columns

  log(sprintf("%s: QC check (goodSamplesGenes)", sex_lvl))
  gsg <- goodSamplesGenes(datExpr, verbose = 0)
  if (!gsg$allOK) {
    log(sprintf("%s: removing %d bad genes, %d bad samples flagged by goodSamplesGenes", sex_lvl, sum(!gsg$goodGenes), sum(!gsg$goodSamples)))
    datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
    ph <- ph[gsg$goodSamples]
  }

  log(sprintf("%s: selecting soft-thresholding power", sex_lvl))
  sft <- pickSoftThreshold(datExpr, powerVector = c(seq(1, 10, 1), seq(12, 20, 2)),
                            networkType = "signed", RsquaredCut = 0.85, verbose = 0)
  fi <- sft$fitIndices
  power <- fi$Power[which.max(fi$SFT.R.sq)]   # best-fitting power actually observed, not a hardcoded value
  reached_cut <- max(fi$SFT.R.sq) >= 0.85
  log(sprintf("%s: RsquaredCut=0.85 %s by any tested power (best %.3f at power %d); using best-observed power=%d",
              sex_lvl, if (reached_cut) "reached" else "NOT reached", max(fi$SFT.R.sq), power, power))

  log(sprintf("%s: running blockwiseModules (network construction + module detection)", sex_lvl))
  net <- blockwiseModules(datExpr, power = power, networkType = "signed", TOMType = "signed",
                           minModuleSize = 20, mergeCutHeight = 0.25, deepSplit = 2,
                           numericLabels = FALSE, verbose = 0, maxBlockSize = 5000)
  n_real_modules <- length(unique(net$colors)) - as.integer("grey" %in% net$colors)
  log(sprintf("%s: %d real modules detected, %d/%d probes unassigned (grey)",
              sex_lvl, n_real_modules, sum(net$colors == "grey"), length(net$colors)))

  MEs <- net$MEs
  group01 <- as.numeric(ph$group) - 1   # 0=Control, 1=RA
  mod_cor <- cor(MEs, group01, use = "p")
  mod_p   <- corPvalueStudent(mod_cor, nrow(MEs))
  mt <- data.table(module = sub("^ME", "", colnames(MEs)),
                    n_cpgs = as.integer(table(net$colors)[sub("^ME", "", colnames(MEs))]),
                    cor_RA = as.numeric(mod_cor), p_RA = as.numeric(mod_p))
  mt[module != "grey", fdr_RA := p.adjust(p_RA, method = "BH")]
  setorder(mt, p_RA)
  log(sprintf("%s: module-trait correlation done. Real (non-grey) modules at FDR<0.05: %d",
              sex_lvl, sum(mt$fdr_RA < 0.05 & mt$module != "grey", na.rm = TRUE)))

  colors <- data.table(cpg = colnames(datExpr), module = net$colors)
  list(sex = sex_lvl, sft = sft, power = power, moduleTrait = mt, colors = colors)
}

res_F <- run_wgcna("F", resid_F)
res_M <- run_wgcna("M", resid_M)

## ---- 3b. male suggestive module tier (nominal, NOT genome-wide significant) --
suggestive_thr_wgcna <- 0.05
male_suggestive <- res_M$moduleTrait[p_RA < suggestive_thr_wgcna & module != "grey"]
log(sprintf("M: suggestive module tier (nominal p<%.2f, not genome-wide significant): %d module(s)",
            suggestive_thr_wgcna, nrow(male_suggestive)))

## ---- 3c. post-hoc module consolidation to a target module count --------------
TARGET_MODULES <- 10
merge_to_target <- function(sex_lvl, resid, colors_dt) {
  idx <- which(pheno$sex == sex_lvl)
  ph  <- droplevels(pheno[idx])
  resid <- resid[match(colors_dt$cpg, rownames(resid)), ]   # guarantee probe-order alignment
  stopifnot(identical(rownames(resid), colors_dt$cpg))
  datExpr <- t(resid)
  colors_chr <- colors_dt$module

  cutHeights <- seq(0.25, 0.90, by = 0.05)
  chosen <- NULL
  for (ch in cutHeights) {
    mm <- mergeCloseModules(datExpr, colors_chr, cutHeight = ch, verbose = 0)
    n_real <- length(unique(mm$colors)) - as.integer("grey" %in% mm$colors)
    log(sprintf("%s: mergeCloseModules cutHeight=%.2f -> %d real modules", sex_lvl, ch, n_real))
    chosen <- list(cutHeight = ch, merge = mm, n_real = n_real)
    if (n_real <= TARGET_MODULES) break
  }

  MEs <- chosen$merge$newMEs
  group01 <- as.numeric(ph$group) - 1
  mod_cor <- cor(MEs, group01, use = "p")
  mod_p   <- corPvalueStudent(mod_cor, nrow(MEs))
  mt <- data.table(module = sub("^ME", "", colnames(MEs)),
                    n_cpgs = as.integer(table(chosen$merge$colors)[sub("^ME", "", colnames(MEs))]),
                    cor_RA = as.numeric(mod_cor), p_RA = as.numeric(mod_p))
  mt[module != "grey", fdr_RA := p.adjust(p_RA, method = "BH")]   # grey excluded, see Section 3
  setorder(mt, p_RA)
  log(sprintf("%s: consolidated to %d real modules at cutHeight=%.2f (target was <=%d)",
              sex_lvl, chosen$n_real, chosen$cutHeight, TARGET_MODULES))
  list(sex = sex_lvl, cutHeight = chosen$cutHeight, n_real = chosen$n_real, moduleTrait = mt,
       colors = data.table(cpg = colors_dt$cpg, module = chosen$merge$colors))
}
res_F_m <- merge_to_target("F", resid_F, res_F$colors)
res_M_m <- merge_to_target("M", resid_M, res_M$colors)

## ---- 4. figures ------------------------------------------------------------
sft_plot <- function(sft, power, path) {
  png(path, FIG$w, FIG$h, res = FIG$res)
  par(mfrow = c(1, 2))
  fi <- sft$fitIndices
  plot(fi$Power, -sign(fi$slope) * fi$SFT.R.sq, type = "n",
       xlab = "Soft threshold power", ylab = expression("Scale free topology " ~ R^2))
  text(fi$Power, -sign(fi$slope) * fi$SFT.R.sq, labels = fi$Power,
       col = ifelse(fi$Power == power, "firebrick", "steelblue"))
  abline(h = 0.85, col = "grey50", lty = 2)
  plot(fi$Power, fi$mean.k., type = "n", xlab = "Soft threshold power", ylab = "Mean connectivity")
  text(fi$Power, fi$mean.k., labels = fi$Power, col = ifelse(fi$Power == power, "firebrick", "steelblue"))
  dev.off()
}
sft_plot(res_F$sft, res_F$power, file.path(DIR$fig, "softthreshold_female.png"))
sft_plot(res_M$sft, res_M$power, file.path(DIR$fig, "softthreshold_male.png"))

moduletrait_plot <- function(mt, path) {
  mt2 <- mt[module != "grey"]
  setorder(mt2, cor_RA)
  cor_mat <- cbind(Control = -mt2$cor_RA, RA = mt2$cor_RA)
  p_mat   <- cbind(Control =  mt2$p_RA,   RA = mt2$p_RA)
  rownames(cor_mat) <- rownames(p_mat) <- mt2$module
  REF_ROWS <- 18
  n_mod <- nrow(mt2)
  cex_text <- min(0.6, 0.6 * REF_ROWS / n_mod)
  cex_lab  <- min(0.7, 0.7 * REF_ROWS / n_mod)
  text_mat <- matrix(sprintf("r=%.2f, p=%s", cor_mat, formatC(p_mat, format = "e", digits = 1)),
                      nrow = nrow(cor_mat), dimnames = dimnames(cor_mat))
  png(path, FIG$w, FIG$h, res = FIG$res)
  par(mar = c(5, 8, 1, 2))
  labeledHeatmap(Matrix = cor_mat, xLabels = colnames(cor_mat),
                 yLabels = paste0("ME", mt2$module), ySymbols = mt2$module,
                 colorLabels = TRUE, colors = blueWhiteRed(50),
                 textMatrix = text_mat, setStdMargins = FALSE,
                 cex.text = cex_text, cex.lab.y = cex_lab, zlim = c(-1, 1), main = "")
  dev.off()
}
moduletrait_plot(res_F$moduleTrait, file.path(DIR$fig, "moduletrait_female.png"))
moduletrait_plot(res_M$moduleTrait, file.path(DIR$fig, "moduletrait_male.png"))
moduletrait_plot(res_F_m$moduleTrait, file.path(DIR$fig, "moduletrait_female_merged10.png"))
moduletrait_plot(res_M_m$moduleTrait, file.path(DIR$fig, "moduletrait_male_merged10.png"))

## ---- 5. enrichment of RA-associated modules for DMP/DMR biomarker candidates --
biomarker_F <- fread(file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", "biomarker_panel_female.csv"))
biomarker_M <- fread(file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", "biomarker_panel_male.csv"))

enrichment_test <- function(res, biomarker_panel, sex_lvl) {
  sig_modules <- res$moduleTrait[fdr_RA < 0.05 & module != "grey", module]
  if (length(sig_modules) == 0) {
    log(sprintf("%s: no real RA-associated modules at FDR<0.05 -- enrichment test not applicable", sex_lvl))
    return(data.table())
  }
  background <- res$colors$cpg
  in_panel <- background %in% biomarker_panel$cpg
  out <- rbindlist(lapply(sig_modules, function(m) {
    in_module <- res$colors$module == m
    tab <- matrix(c(sum(in_module & in_panel), sum(in_module & !in_panel),
                     sum(!in_module & in_panel), sum(!in_module & !in_panel)), nrow = 2)
    ft <- fisher.test(tab)
    data.table(module = m, n_cpgs = sum(in_module), n_panel_in_module = sum(in_module & in_panel),
               n_panel_total = sum(in_panel), odds_ratio = unname(ft$estimate), p_value = ft$p.value)
  }))
  out[, fdr := p.adjust(p_value, method = "BH")]
  setorder(out, p_value)
  log(sprintf("%s: tested %d real RA-associated module(s) for biomarker-panel enrichment", sex_lvl, length(sig_modules)))
  out
}
enrich_F <- enrichment_test(res_F, biomarker_F, "F")
enrich_M <- enrichment_test(res_M, biomarker_M, "M")

## ---- 6. save ------------------------------------------------------------------
log("saving")
fwrite(res_F$moduleTrait, file.path(DIR$tab, "module_trait_female.csv"))
fwrite(res_M$moduleTrait, file.path(DIR$tab, "module_trait_male.csv"))
fwrite(merge(res_F$colors, gene_map, by = "cpg", all.x = TRUE), file.path(DIR$tab, "module_assignment_female.csv"))
fwrite(merge(res_M$colors, gene_map, by = "cpg", all.x = TRUE), file.path(DIR$tab, "module_assignment_male.csv"))
if (nrow(enrich_F) > 0) fwrite(enrich_F, file.path(DIR$tab, "biomarker_enrichment_female.csv"))
if (nrow(enrich_M) > 0) fwrite(enrich_M, file.path(DIR$tab, "biomarker_enrichment_male.csv"))
fwrite(male_suggestive, file.path(DIR$tab, "module_trait_male_suggestive.csv"))
fwrite(res_F_m$moduleTrait, file.path(DIR$tab, "module_trait_female_merged10.csv"))
fwrite(res_M_m$moduleTrait, file.path(DIR$tab, "module_trait_male_merged10.csv"))
fwrite(res_F_m$colors, file.path(DIR$tab, "module_assignment_female_merged10.csv"))
fwrite(res_M_m$colors, file.path(DIR$tab, "module_assignment_male_merged10.csv"))
saveRDS(list(female = res_F[c("power", "moduleTrait", "colors")], male = res_M[c("power", "moduleTrait", "colors")]),
        F$wgcna_rds)
log("DONE.")
