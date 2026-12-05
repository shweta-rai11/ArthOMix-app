#!/usr/bin/env Rscript
# 03_wgcna_pooled_network.R -- pooled (all-sample) weighted co-methylation
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({
  library(data.table); library(WGCNA); library(ggplot2); library(pheatmap)
  library(reshape2); library(matrixStats)
})
options(stringsAsFactors = FALSE)
cor <- WGCNA::cor   # see 01_wgcna_sexstratified.R: blockwiseModules() needs WGCNA's cor()
enableWGCNAThreads(nThreads = max(1, PARAM$cores))

# Step 0: configuration - every tunable lives here
CFG <- list(
  seed              = PARAM$seed,
  ntop              = 12000,    # CpGs kept for the network (top by residual MAD), one block
  drop_outliers     = TRUE,     # remove sample outliers flagged by the sample tree
  outlier_sd        = 3,        # outlier cut = mean(merge height) + k*sd
  network_type      = "signed",
  tom_type          = "signed",
  cor_type          = "pearson",
  power_mode        = "auto",   # "auto" = pickSoftThreshold estimate, else best observed; or a number
  rsq_cut           = 0.85,
  max_block_size    = 12000,    # >= ntop: keep every CpG in ONE block
  min_module_size   = 30,
  merge_cut_height  = 0.25,     # merge MEs correlated > 0.75
  disease_trait     = "RA",
  dm_min_abs_cor    = 0.20,     # |cor(ME, RA)| threshold (see header)
  dm_max_p          = 1e-8,     # module-trait p threshold
  hub_kME           = 0.80,
  hub_GS            = 0.20,
  dmr_fdr           = 0.05,     # region-level BH FDR defining the sex-stratified DMR CpG sets
  use_cache         = TRUE
)
set.seed(CFG$seed)

STAGE_DIR <- file.path(ROOT, "06_WGCNA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
for (d in c(DIR$fig, DIR$tab)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
hdr <- function(x) cat("\n", strrep("=", 74), "\n", x, "\n", strrep("=", 74), "\n", sep = "")
now <- function() format(Sys.time(), "%H:%M:%S")

net_key <- paste(CFG$seed, CFG$ntop, CFG$drop_outliers, CFG$outlier_sd, CFG$network_type,
                 CFG$tom_type, CFG$cor_type, CFG$power_mode, CFG$rsq_cut, CFG$max_block_size,
                 CFG$min_module_size, CFG$merge_cut_height, sep = "|")
key_hash <- sprintf("%08x", sum(utf8ToInt(net_key) * seq_len(nchar(net_key))))
cache_of <- function(what) file.path(DIR$proc, sprintf("wgcna_pooled_%s_%s.rds", what, key_hash))

hdr("STEP 0  CONFIGURATION")
say("cache key            : %s", key_hash)
say("network / TOM type   : %s / %s", CFG$network_type, CFG$tom_type)
say("CpG filter           : top %d by MAD of known-covariate residual M-values", CFG$ntop)
say("disease-module rule  : |cor(ME, %s)| >= %.2f  AND  p < %g", CFG$disease_trait, CFG$dm_min_abs_cor, CFG$dm_max_p)

# Step 1: load data, build the pooled known-covariate residual input
hdr("STEP 1  LOAD DATA AND BUILD THE POOLED NETWORK INPUT")
pheno <- readRDS(F$pheno_celltype_rds)
pheno <- pheno[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))]
pheno <- pheno[gsm %in% train_gsms()]
pheno[, group := factor(group, levels = c("Control", "RA"))]
pheno[, sex := factor(sex, levels = c("F", "M"))]
pheno[, smoking := factor(smoking)]
CELLTYPES <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
ref_ct <- names(which.max(sapply(CELLTYPES, function(ct) mean(pheno[[ct]]))))
adj_ct <- setdiff(CELLTYPES, ref_ct)
say("samples with complete covariates : %d  (RA=%d Control=%d | F=%d M=%d)", nrow(pheno),
    sum(pheno$group == "RA"), sum(pheno$group == "Control"), sum(pheno$sex == "F"), sum(pheno$sex == "M"))
say("residualised for                 : age + smoking + %s  (reference cell type: %s)",
    paste(adj_ct, collapse = " + "), ref_ct)
say("NOT residualised for             : sex, RA status (both used as traits)")

input_file <- file.path(DIR$proc, sprintf("wgcna_pooled_input_top%d.rds", CFG$ntop))
if (CFG$use_cache && file.exists(input_file)) {
  inp <- readRDS(input_file); say("loaded cached pooled input %s", basename(input_file))
} else {
  say("[%s] loading beta_raw.rds (chunked residualisation, %d-probe chunks)", now(), 20000)
  beta <- readRDS(F$beta_rds)
  keep <- match(pheno$gsm, colnames(beta)); stopifnot(!anyNA(keep))
  X  <- model.matrix(as.formula(paste("~ age + smoking +", paste(adj_ct, collapse = " + "))), data = pheno)
  Rm <- diag(nrow(X)) - X %*% solve(crossprod(X)) %*% t(X)   # residual-maker matrix (n x n)
  eps <- 1e-6
  to_M <- function(b) { b <- pmin(pmax(b, eps), 1 - eps); log2(b / (1 - b)) }
  mad_all <- numeric(nrow(beta)); names(mad_all) <- rownames(beta)
  chunks <- split(seq_len(nrow(beta)), ceiling(seq_len(nrow(beta)) / 20000))
  for (ch in chunks) mad_all[ch] <- matrixStats::rowMads(to_M(beta[ch, keep]) %*% Rm)
  top <- order(mad_all, decreasing = TRUE)[seq_len(CFG$ntop)]
  resid <- to_M(beta[top, keep]) %*% Rm
  dimnames(resid) <- list(rownames(beta)[top], pheno$gsm)
  rm(beta); invisible(gc())
  inp <- list(resid = resid, mad_all = mad_all, mad_cut = min(mad_all[top]), gsm = pheno$gsm)
  saveRDS(inp, input_file)
  say("[%s] built %d x %d residual matrix, MAD cutoff %.4f -> %s", now(), nrow(resid), ncol(resid), inp$mad_cut, basename(input_file))
}
stopifnot(identical(inp$gsm, pheno$gsm))
expr_all <- inp$resid; meta_all <- as.data.frame(pheno); rownames(meta_all) <- meta_all$gsm
say("methylation : %d CpGs x %d samples", nrow(expr_all), ncol(expr_all))

# Step 2: QC - goodSamplesGenes, then sample-outlier detection and removal
hdr("STEP 2  QUALITY CONTROL")
datExpr0 <- t(expr_all)
gsg <- goodSamplesGenes(datExpr0, verbose = 0)
say("goodSamplesGenes: %d/%d CpGs OK, %d/%d samples OK", sum(gsg$goodGenes), length(gsg$goodGenes), sum(gsg$goodSamples), length(gsg$goodSamples))
if (!gsg$allOK) datExpr0 <- datExpr0[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
sample_tree <- hclust(dist(datExpr0), method = "average")
cut_height  <- mean(sample_tree$height) + CFG$outlier_sd * sd(sample_tree$height)
outlier_cl  <- cutreeStatic(sample_tree, cutHeight = cut_height, minSize = 1)
keep_samp   <- outlier_cl == names(sort(table(outlier_cl), decreasing = TRUE))[1]
n_out       <- sum(!keep_samp)
say("outlier cut height : %.2f  (mean + %g*sd of merge heights)", cut_height, CFG$outlier_sd)
say("sample outliers    : %d  -> %s", n_out, if (CFG$drop_outliers && n_out > 0) "REMOVED" else "retained")
outlier_ids <- rownames(datExpr0)[!keep_samp]
if (n_out > 0) say("  %s", paste(outlier_ids, collapse = ", "))
if (CFG$drop_outliers && n_out > 0) datExpr0 <- datExpr0[keep_samp, , drop = FALSE]

# Step 3: CpG filter (already applied when the input was built; reported here)
hdr("STEP 3  CpG FILTER")
datExpr <- datExpr0; cpg_dropped <- character(0)
say("CpG filter : top %d of %d QC-passing CpGs by residual MAD (cutoff log10(MAD) = %.3f)",
    CFG$ntop, length(inp$mad_all), log10(inp$mad_cut))
say("final matrix   : %d samples x %d CpGs", nrow(datExpr), ncol(datExpr))
meta <- meta_all[rownames(datExpr), , drop = FALSE]
stopifnot(identical(rownames(datExpr), meta$gsm))

# Step 4: trait matrix
hdr("STEP 4  TRAIT MATRIX")
traits <- data.frame(
  RA        = as.numeric(meta$group == "RA"),
  Control   = as.numeric(meta$group == "Control"),
  Female    = as.numeric(meta$sex == "F"),
  Male      = as.numeric(meta$sex == "M"),
  RA_Female = as.numeric(meta$group == "RA" & meta$sex == "F"),
  RA_Male   = as.numeric(meta$group == "RA" & meta$sex == "M"),
  Control_Female = as.numeric(meta$group == "Control" & meta$sex == "F"),
  Control_Male   = as.numeric(meta$group == "Control" & meta$sex == "M"),
  Age       = as.numeric(meta$age),
  row.names = rownames(datExpr))
print(colSums(traits[, setdiff(names(traits), "Age")]))

# Step 5: soft-thresholding power
hdr("STEP 5  SOFT-THRESHOLDING POWER")
powers <- c(1:10, seq(12, 20, by = 2))
say("[%s] pickSoftThreshold ...", now())
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = CFG$network_type,
                         corFnc = "cor", corOptions = list(use = "p"), RsquaredCut = CFG$rsq_cut, verbose = 0)
fitI <- sft$fitIndices
sfR2 <- -sign(fitI[, 3]) * fitI[, 2]
auto_power <- sft$powerEstimate
fit_fails  <- is.na(auto_power)
best_power <- fitI$Power[which.max(sfR2)]
soft_power <- if (is.numeric(CFG$power_mode)) CFG$power_mode else if (!fit_fails) auto_power else best_power
say("scale-free fit reaches R^2 >= %.2f : %s", CFG$rsq_cut, if (fit_fails) "NO" else "YES")
say("pickSoftThreshold estimate        : %s", ifelse(fit_fails, "NA", auto_power))
say("best observed signed R^2          : %.3f at power %d", max(sfR2), best_power)
say("POWER USED                        : %d   (mode = %s)", soft_power, CFG$power_mode)
say("  scale-free R^2 at chosen power   : %.3f", sfR2[fitI[, 1] == soft_power])
say("  mean connectivity at that power  : %.1f", fitI[fitI[, 1] == soft_power, 5])
print(data.frame(power = fitI[, 1], signed_R2 = round(sfR2, 3), slope = round(fitI[, 3], 2), mean_k = round(fitI[, 5], 1)))
fwrite(data.table(power = fitI[, 1], signed_R2 = sfR2, slope = fitI[, 3], mean_k = fitI[, 5],
                  median_k = fitI[, 6], max_k = fitI[, 7]), file.path(DIR$tab, "WGCNA_pooled_01_soft_threshold.csv"))

# Step 6: network construction + module detection (one block)
hdr("STEP 6  NETWORK CONSTRUCTION")
build_net <- function(X, pw) {
  blockwiseModules(X, power = pw, networkType = CFG$network_type, TOMType = CFG$tom_type,
                   corType = CFG$cor_type, maxBlockSize = CFG$max_block_size,
                   minModuleSize = CFG$min_module_size, reassignThreshold = 0,
                   mergeCutHeight = CFG$merge_cut_height, numericLabels = TRUE,
                   pamRespectsDendro = FALSE, saveTOMs = FALSE, randomSeed = CFG$seed, verbose = 0)
}
net_file <- cache_of("net")
if (CFG$use_cache && file.exists(net_file)) {
  net <- readRDS(net_file); say("loaded cached network (key %s)", key_hash)
} else {
  say("[%s] building network (%d CpGs, power %d, one block) ...", now(), ncol(datExpr), soft_power)
  net <- build_net(datExpr, soft_power); saveRDS(net, net_file)
  say("[%s] network built", now())
}
stopifnot(length(net$blockGenes) == 1)   # the dendrogram figure must show the whole network
moduleColors <- labels2colors(net$colors); names(moduleColors) <- colnames(datExpr)
mod_sizes <- sort(table(moduleColors), decreasing = TRUE)
n_modules <- length(setdiff(names(mod_sizes), "grey"))
say("modules detected: %d (plus grey = %d unassigned CpGs)", n_modules, if ("grey" %in% names(mod_sizes)) mod_sizes[["grey"]] else 0)
print(mod_sizes)

# Step 7: module eigengenes
hdr("STEP 7  MODULE EIGENGENES")
MEs <- orderMEs(moduleEigengenes(datExpr, moduleColors)$eigengenes)
say("eigengenes: %d modules x %d samples", ncol(MEs), nrow(MEs))

# Step 8: module-trait correlation
hdr("STEP 8  MODULE-TRAIT CORRELATION")
nSamples <- nrow(datExpr)
mtCor <- stats::cor(MEs, traits, use = "pairwise.complete.obs")
mtP   <- corPvalueStudent(mtCor, nSamples)
mt_tab <- data.table(
  module    = sub("^ME", "", rownames(mtCor)),
  size      = as.integer(mod_sizes[sub("^ME", "", rownames(mtCor))]),
  cor_RA    = round(mtCor[, CFG$disease_trait], 3),
  p_RA      = signif(mtP[, CFG$disease_trait], 3),
  cor_Male  = round(mtCor[, "Male"], 3),
  p_Male    = signif(mtP[, "Male"], 3),
  direction = ifelse(mtCor[, CFG$disease_trait] > 0, "hyper in RA", "hypo in RA"))
mt_tab[module != "grey", fdr_RA := p.adjust(p_RA, method = "BH")]
setorder(mt_tab, -cor_RA)
fwrite(mt_tab, file.path(DIR$tab, "WGCNA_pooled_02_module_trait.csv"))
print(mt_tab)

# Step 9: disease module selection (data-driven)
hdr("STEP 9  DISEASE MODULE SELECTION (data-driven)")
dm <- mt_tab[module != "grey" & abs(cor_RA) >= CFG$dm_min_abs_cor & p_RA < CFG$dm_max_p]
if (!nrow(dm)) {
  say("WARNING: no module meets |cor|>=%.2f & p<%g; falling back to the single most RA-correlated non-grey module.",
      CFG$dm_min_abs_cor, CFG$dm_max_p)
  dm <- mt_tab[module != "grey"][which.max(abs(cor_RA))]
}
disease_modules <- dm$module
disease_cpgs    <- names(moduleColors)[moduleColors %in% disease_modules]
say("rule            : |cor(ME,%s)| >= %.2f AND p < %g", CFG$disease_trait, CFG$dm_min_abs_cor, CFG$dm_max_p)
say("DISEASE MODULES : %s", paste(sprintf("%s (r=%+.2f, n=%d)", dm$module, dm$cor_RA, dm$size), collapse = " | "))
say("disease CpGs    : %d", length(disease_cpgs))
fwrite(dm, file.path(DIR$tab, "WGCNA_pooled_03_disease_modules.csv"))

# Step 10: kME (module membership) and GS (CpG significance for RA)
hdr("STEP 10  kME AND CpG SIGNIFICANCE")
cpg_pos <- readRDS(F$cpg_pos_rds)[, .(cpg, gene = as.character(gene), chr, pos)]
cpg_pos[gene == "" | is.na(gene), gene := NA_character_]
kME   <- signedKME(datExpr, MEs)
GS_RA <- as.numeric(stats::cor(datExpr, traits[[CFG$disease_trait]], use = "pairwise.complete.obs"))
names(GS_RA) <- colnames(datExpr)
cpg_tab <- data.table(
  cpg    = colnames(datExpr),
  module = moduleColors[colnames(datExpr)],
  GS_RA  = round(GS_RA, 3),
  kME_own = round(vapply(colnames(datExpr), function(g) kME[g, paste0("kME", moduleColors[[g]])], numeric(1)), 3),
  is_disease_module = moduleColors[colnames(datExpr)] %in% disease_modules)
cpg_tab <- merge(cpg_tab, cpg_pos, by = "cpg", all.x = TRUE, sort = FALSE)
fwrite(cpg_tab, file.path(DIR$tab, "WGCNA_pooled_05_cpg_module_assignment.csv"))
fwrite(cpg_tab[is_disease_module == TRUE, .(cpg, module, gene, chr, pos)], file.path(DIR$tab, "WGCNA_pooled_04_disease_module_cpgs.csv"))
say("CpG table: %d CpGs | in a disease module: %d", nrow(cpg_tab), sum(cpg_tab$is_disease_module))

# Step 11: hub CpGs within each disease module (intramodular connectivity)
hdr("STEP 11  HUB CpGs PER DISEASE MODULE")
hub_list <- rbindlist(lapply(disease_modules, function(mc) {
  g <- names(moduleColors)[moduleColors == mc]
  a <- adjacency(datExpr[, g, drop = FALSE], power = soft_power, type = CFG$network_type, corFnc = "cor", corOptions = list(use = "p"))
  diag(a) <- 0
  d <- data.table(module = mc, cpg = g, gene = cpg_pos$gene[match(g, cpg_pos$cpg)],
                  kME = round(kME[g, paste0("kME", mc)], 3), GS_RA = round(GS_RA[g], 3),
                  connectivity = round(rowSums(a), 2))
  setorder(d, -connectivity)
  d[, is_hub := abs(kME) > CFG$hub_kME & abs(GS_RA) > CFG$hub_GS]
  say("  %-11s %5d CpGs | hubs (|kME|>%.2f & |GS|>%.2f): %d", mc, nrow(d), CFG$hub_kME, CFG$hub_GS, sum(d$is_hub))
  d }))
fwrite(hub_list, file.path(DIR$tab, "WGCNA_pooled_06_disease_module_hubs.csv"))
fwrite(hub_list[is_hub == TRUE][order(module, -kME)], file.path(DIR$tab, "WGCNA_pooled_07_hub_cpgs_only.csv"))

# Step 12: per-sex networks on the same CpGs at the same power (dendrogram panels)
hdr("STEP 12  SEX NETWORKS")
fs <- rownames(datExpr)[meta$sex == "F"]; ms <- rownames(datExpr)[meta$sex == "M"]
say("female n=%d | male n=%d", length(fs), length(ms))
eF <- datExpr[fs, , drop = FALSE]; eM <- datExpr[ms, , drop = FALSE]
sex_file <- cache_of("sexnet")
if (CFG$use_cache && file.exists(sex_file)) {
  sn <- readRDS(sex_file); say("loaded cached sex networks")
} else {
  say("[%s] building female network ...", now()); nF <- build_net(eF, soft_power)
  say("[%s] building male network ...", now());   nM <- build_net(eM, soft_power)
  sn <- list(female = nF, male = nM); saveRDS(sn, sex_file); say("[%s] sex networks built", now())
}
colF <- labels2colors(sn$female$colors); colM <- labels2colors(sn$male$colors)
say("female modules: %d | male modules: %d", length(setdiff(unique(colF), "grey")), length(setdiff(unique(colM), "grey")))

# Step 13: the candidate step - disease-module CpGs n sex-stratified DMR CpGs
hdr("STEP 13  DISEASE-MODULE  n  SEX-STRATIFIED DMR CpGs   (the candidate step)")
pos_dt <- copy(cpg_pos)[!is.na(pos) & !is.na(chr)][, `:=`(start = pos, end = pos)]
setkey(pos_dt, chr, start, end)
dmr_sets <- list(); cand <- list()
ov <- rbindlist(lapply(c("Female", "Male"), function(sx) {
  sxl <- tolower(sx)
  dmr <- fread(file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", sprintf("dmr_%s_full.csv", sxl)))
  dmr_sig <- dmr[dmr_fdr < CFG$dmr_fdr][, .(chr = seqnames, start, end, meandiff, dmr_fdr)]
  setkey(dmr_sig, chr, start, end)
  hits <- foverlaps(pos_dt, dmr_sig, by.x = c("chr", "start", "end"), by.y = c("chr", "start", "end"), nomatch = NULL)
  hits <- hits[order(dmr_fdr)][!duplicated(cpg)]            # one direction per CpG: its most significant DMR
  dset <- data.table(cpg = hits$cpg, dir = ifelse(hits$meandiff > 0, "hyper in RA", "hypo in RA"), dmr_fdr = hits$dmr_fdr)
  dmp <- fread(file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", sprintf("dmp_%s_full.csv", sxl)))[, .(cpg, logFC_M, dbeta, fdr_bacon)]
  dmr_sets[[sx]] <<- dset
  hit <- intersect(disease_cpgs, dset$cpg)
  cand[[sx]] <<- merge(dset[cpg %in% hit], dmp, by = "cpg", all.x = TRUE)
  cand[[sx]] <<- merge(cand[[sx]], cpg_tab[, .(cpg, module, gene, GS_RA, kME_own)], by = "cpg")[order(-abs(logFC_M))]
  fwrite(cand[[sx]], file.path(DIR$tab, sprintf("WGCNA_pooled_11_candidates_%s.csv", sxl)))
  say("%s: %d DMRs at FDR<%.2f -> %d array CpGs (%d hyper, %d hypo); in network: %d; candidates: %d",
      sx, nrow(dmr_sig), CFG$dmr_fdr, nrow(dset), sum(dset$dir == "hyper in RA"), sum(dset$dir == "hypo in RA"),
      sum(dset$cpg %in% colnames(datExpr)), length(hit))
  data.table(sex = sx, n_sig_DMR = nrow(dmr_sig), n_DMR_cpgs = nrow(dset), n_DMR_cpgs_in_network = sum(dset$cpg %in% colnames(datExpr)),
             n_disease_cpgs = length(disease_cpgs), n_candidates = length(hit))
}))
fwrite(ov, file.path(DIR$tab, "WGCNA_pooled_12_candidate_summary.csv")); print(ov)
say("Female n=%d | Male n=%d | shared=%d", nrow(cand$Female), nrow(cand$Male), length(intersect(cand$Female$cpg, cand$Male$cpg)))

# Step 14: explicit, named export
hdr("STEP 14  EXPORT")
saveRDS(list(
  config = CFG, cache_key = key_hash, soft_power = soft_power, power_auto = auto_power, sft_fit = fitI,
  datExpr = datExpr, meta = meta, traits = traits, moduleColors = moduleColors, MEs = MEs, kME = kME, GS_RA = GS_RA,
  cpg_tab = cpg_tab, moduleTraitCor = mtCor, moduleTraitP = mtP, module_trait_table = mt_tab,
  disease_modules = disease_modules, disease_cpgs = disease_cpgs, hub_table = hub_list,
  dmr_sets = dmr_sets, candidates = cand, outliers_removed = outlier_ids,
  sex_colors = list(female = colF, male = colM)),
  file.path(DIR$proc, "wgcna_pooled_results.rds"))
say("wrote data/processed/wgcna_pooled_results.rds")

# Figures: individual panels at the reference script's native sizes (inches), 300 dpi
hdr("FIGURES")
pngf <- function(n, w = 1100, h = 800) png(file.path(DIR$fig, paste0(n, ".png")),
                                           width = w / 110, height = h / 110, units = "in", res = 300)
gg <- function(p, n, w, h) ggsave(file.path(DIR$fig, paste0(n, ".png")), p, width = w, height = h, dpi = 300, bg = "white")

# F01 CpG variability + filter cutoff
pngf("fig_wgcna_01_cpg_variance"); hist(log10(inp$mad_all), breaks = 60,
  main = "CpG variability and filter cutoff", xlab = "log10(MAD of residual M-value)", col = "lightblue", border = "white")
abline(v = log10(inp$mad_cut), col = "red", lty = 2, lwd = 2)
legend("topright", sprintf("top %s cutoff", format(CFG$ntop, big.mark = ",")), col = "red", lty = 2, lwd = 2, bty = "n"); dev.off()

# F02 sample clustering + outlier line
pngf("fig_wgcna_02_sample_clustering", 1400, 650); par(mar = c(2, 5, 3, 2))
plot(sample_tree, main = sprintf("Sample clustering (outliers removed: %d)", n_out), sub = "", xlab = "", cex = 0.25)
abline(h = cut_height, col = "red", lty = 2, lwd = 2); dev.off()

# F03 soft threshold
pngf("fig_wgcna_03_soft_threshold", 1300, 620); par(mfrow = c(1, 2))
plot(fitI[, 1], sfR2, type = "n", xlab = "Soft threshold (power)", ylab = "Scale-free topology fit, signed R^2", main = "Scale independence")
text(fitI[, 1], sfR2, labels = powers, col = "red", cex = 0.9)
abline(h = CFG$rsq_cut, col = "red", lty = 2); abline(v = soft_power, col = "blue", lty = 3, lwd = 2)
plot(fitI[, 1], fitI[, 5], type = "n", xlab = "Soft threshold (power)", ylab = "Mean connectivity", main = "Mean connectivity")
text(fitI[, 1], fitI[, 5], labels = powers, col = "red", cex = 0.9)
abline(v = soft_power, col = "blue", lty = 3, lwd = 2); par(mfrow = c(1, 1)); dev.off()

# F04 dendrogram + module colours
pngf("fig_wgcna_04_dendrogram", 1300, 800)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]], "Module colours", dendroLabels = FALSE,
  hang = 0.03, addGuide = TRUE, guideHang = 0.05, main = sprintf("CpG dendrogram, %d modules (power %d)", n_modules, soft_power)); dev.off()

# F05 module-trait heatmap (disease + sex), disease modules starred
Cm <- cbind(`Disease\n(RA vs Control)` = mtCor[, "RA"], `Sex\n(M vs F)` = mtCor[, "Male"])
Pm <- cbind(mtP[, "RA"], mtP[, "Male"])
oo <- order(-Cm[, 1]); Cm <- Cm[oo, , drop = FALSE]; Pm <- Pm[oo, , drop = FALSE]
txt <- paste0(signif(Cm, 2), "\n(", signif(Pm, 1), ")"); dim(txt) <- dim(Cm)
ylab <- sub("^ME", "", rownames(Cm)); ylab <- ifelse(ylab %in% disease_modules, paste0("* ", ylab), ylab)
pngf("fig_wgcna_05_module_trait", 700, 1000); par(mar = c(6, 10, 4, 4))
labeledHeatmap(Cm, xLabels = colnames(Cm), yLabels = rownames(Cm), ySymbols = ylab, colorLabels = FALSE,
  colors = blueWhiteRed(50), textMatrix = txt, setStdMargins = FALSE, cex.text = 0.8, zlim = c(-1, 1),
  main = "Module-trait relationships\n(* = disease module)"); dev.off()

# F07 ME correlation heatmap
mec <- stats::cor(MEs, use = "pairwise.complete.obs"); rownames(mec) <- colnames(mec) <- sub("^ME", "", colnames(MEs))
pngf("fig_wgcna_07_ME_correlation", 1100, 1000)
print(pheatmap(mec, color = colorRampPalette(c("blue", "white", "red"))(50), breaks = seq(-1, 1, length.out = 51),
  fontsize = 8, main = "Module eigengene correlation")); dev.off()

# F08 kME vs GS for each disease module
p8 <- ggplot(hub_list, aes(kME, GS_RA, colour = is_hub)) + geom_point(alpha = .5, size = 1.2) +
  geom_vline(xintercept = c(-CFG$hub_kME, CFG$hub_kME), linetype = 2, colour = "grey50") +
  geom_hline(yintercept = c(-CFG$hub_GS, CFG$hub_GS), linetype = 2, colour = "grey50") +
  facet_wrap(~ module) + scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#B2182B"), name = "Hub") +
  labs(title = "Module membership vs CpG significance for RA", x = "kME (module membership)", y = "GS (correlation with RA)") +
  theme_bw(base_size = 11)
gg(p8, "fig_wgcna_08_kME_vs_GS", 9, 4.5)

# F09 top hub CpGs by connectivity
tops <- hub_list[, head(.SD[order(-connectivity)], 15), by = module]
tops[, label := ifelse(is.na(gene) | gene == "", cpg, sprintf("%s (%s)", cpg, gene))]
tops[, cpg_module := interaction(cpg, module, drop = TRUE)]
p9 <- ggplot(tops, aes(reorder(cpg_module, connectivity), connectivity, fill = module)) +
  geom_col(width = 0.6) + coord_flip() + facet_wrap(~ module, scales = "free") +
  scale_x_discrete(labels = setNames(tops$label, as.character(tops$cpg_module))) + scale_fill_identity() +
  labs(x = NULL, y = "Intramodular connectivity") + theme_bw(base_size = 10)
gg(p9, "fig_wgcna_09_hub_cpgs", 10, 5)

# F10 disease-module methylation heatmap (top 80 by |kME|)
sel <- hub_list[order(-abs(kME))][1:min(80, .N)]$cpg
sa  <- data.frame(RA = factor(meta$group, c("Control", "RA")), Sex = factor(meta$sex, c("F", "M")), row.names = rownames(datExpr))
pngf("fig_wgcna_10_disease_heatmap", 1300, 1000)
print(pheatmap(t(datExpr[, sel]), scale = "row", annotation_col = sa, show_rownames = FALSE, show_colnames = FALSE,
  clustering_distance_rows = "correlation", color = colorRampPalette(c("blue", "white", "red"))(100),
  annotation_colors = list(RA = c(Control = "white", RA = "darkred"), Sex = c(F = "darkgreen", M = "darkblue")),
  main = sprintf("Disease modules (%s): top %d CpGs by |kME|", paste(disease_modules, collapse = "+"), length(sel)))); dev.off()

# F11 disease-module eigengene by group x sex
med <- melt(data.table(sample = rownames(MEs), group = meta$group, sex = meta$sex, MEs[, paste0("ME", disease_modules), drop = FALSE]),
            id.vars = c("sample", "group", "sex"), variable.name = "module", value.name = "ME")
p11 <- ggplot(med, aes(group, ME, fill = group)) + geom_boxplot(outlier.size = .6, alpha = .85) + facet_grid(module ~ sex) +
  scale_fill_manual(values = c(Control = "#1565C0", RA = "#6A1B9A")) + labs(x = NULL, y = "Module eigengene") +
  theme_bw(base_size = 11) + theme(legend.position = "none")
gg(p11, "fig_wgcna_11_ME_by_group_sex", 7, 6)

# F13/F14 sex dendrograms
pngf("fig_wgcna_13_dendro_female", 1300, 600); par(mar = c(2, 5, 3, 2))
plotDendroAndColors(sn$female$dendrograms[[1]], colF[sn$female$blockGenes[[1]]], "Female modules", dendroLabels = FALSE,
  hang = .03, addGuide = TRUE, main = sprintf("CpG dendrogram - FEMALE (n=%d)", length(fs))); dev.off()
pngf("fig_wgcna_14_dendro_male", 1300, 600); par(mar = c(2, 5, 3, 2))
plotDendroAndColors(sn$male$dendrograms[[1]], colM[sn$male$blockGenes[[1]]], "Male modules", dendroLabels = FALSE,
  hang = .03, addGuide = TRUE, main = sprintf("CpG dendrogram - MALE (n=%d)", length(ms))); dev.off()

# F16 the deliverable: candidates per sex
cdf <- rbindlist(lapply(names(cand), function(s) data.table(sex = s, cand[[s]])), use.names = TRUE)
p16 <- ggplot(cdf, aes(logFC_M, GS_RA, colour = module)) + geom_point(alpha = .7, size = 1.6) + facet_wrap(~ sex) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") + geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
  labs(title = "Candidates: disease-module CpGs that are also sex-stratified DMR CpGs",
       x = "M-value difference (RA vs Control, within sex)", y = "CpG significance for RA (WGCNA)") +
  theme_bw(base_size = 11)
gg(p16, "fig_wgcna_16_candidates", 10, 5)

say("[%s] DONE", now())
