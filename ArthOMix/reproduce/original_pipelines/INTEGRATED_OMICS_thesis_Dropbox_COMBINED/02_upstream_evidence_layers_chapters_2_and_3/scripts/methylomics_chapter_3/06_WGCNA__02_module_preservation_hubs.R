#!/usr/bin/env Rscript
# 02_module_preservation_hubs.R -- two additions to the sex-stratified WGCNA
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(WGCNA); library(ggplot2) })
options(stringsAsFactors = FALSE); allowWGCNAThreads(max(1, PARAM$cores - 2))
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "06_WGCNA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
HUB_KME <- 0.80; HUB_GS <- 0.20; N_PERM <- 100; MAX_MOD <- 1000
top_module_of <- function(sx) {
  mt <- fread(file.path(ROOT, "06_WGCNA", "TABLE", sprintf("module_trait_%s_merged10.csv", sx)))
  mt[module != "grey"][order(fdr_RA)][1, module]
}
TOP_MODULE <- c(female = top_module_of("female"), male = top_module_of("male"))
log(sprintf("top RA-associated module: female=%s, male=%s", TOP_MODULE[["female"]], TOP_MODULE[["male"]]))
pheno <- readRDS(F$pheno_celltype_rds); cpg_pos <- readRDS(F$cpg_pos_rds)[, .(cpg, gene = as.character(gene), chr, pos)]
CELLTYPES <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
pheno <- pheno[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))]
pheno <- pheno[gsm %in% train_gsms()]
pheno[, group := factor(group, levels = c("Control", "RA"))]; pheno[, sex := factor(sex, levels = c("F", "M"))]; pheno[, smoking := factor(smoking)]
ref_ct <- names(which.max(sapply(CELLTYPES, function(ct) mean(pheno[[ct]])))); adj_ct <- setdiff(CELLTYPES, ref_ct)
load_sex <- function(sx) {
  f <- file.path(DIR$proc, sprintf("wgcna_input_%s.rds", sx))
  cols <- fread(file.path(DIR$tab, sprintf("module_assignment_%s_merged10.csv", sx)))
  if (file.exists(f)) resid <- readRDS(f) else {
    if (!exists("M_all")) { log("loading beta_raw.rds and building M-values (once)"); beta <- readRDS(F$beta_rds)[, pheno$gsm]; eps <- 1e-6
      M_all <<- log2(pmin(pmax(beta, eps), 1 - eps) / (1 - pmin(pmax(beta, eps), 1 - eps))); rm(beta); gc() }
    ph <- droplevels(pheno[sex == ifelse(sx == "female", "F", "M")])
    Ms <- M_all[cols$cpg, ph$gsm]
    mod0 <- model.matrix(as.formula(paste("~ age + smoking +", paste(adj_ct, collapse = " + "))), data = ph)
    resid <- Ms - limma::lmFit(Ms, mod0)$coefficients %*% t(mod0)
    saveRDS(resid, f); log(sprintf("%s: rebuilt WGCNA input %d probes x %d samples -> %s", sx, nrow(resid), ncol(resid), basename(f)))
  }
  ph <- pheno[match(colnames(resid), gsm)]; stopifnot(identical(ph$gsm, colnames(resid)))
  cols <- cols[match(rownames(resid), cpg)]; stopifnot(identical(cols$cpg, rownames(resid)))
  list(datExpr = t(resid), colors = cols$module, ra01 = as.numeric(ph$group == "RA"), ph = ph)
}
S <- list(female = load_sex("female"), male = load_sex("male"))

## ---- 1. kME, GS, hub CpGs ----------------------------------------------------
hub_all <- rbindlist(lapply(names(S), function(sx) {
  s <- S[[sx]]
  MEs <- moduleEigengenes(s$datExpr, colors = s$colors)$eigengenes
  kme <- signedKME(s$datExpr, MEs, outputColumnName = "kME")
  gs <- as.numeric(cor(s$datExpr, s$ra01, use = "p"))
  d <- data.table(sex = sx, cpg = colnames(s$datExpr), module = s$colors, GS_RA = round(gs, 3))
  d[, kME_own := round(vapply(seq_len(.N), function(i) kme[i, paste0("kME", module[i])], numeric(1)), 3)]
  d[, is_hub := module != "grey" & abs(kME_own) > HUB_KME & abs(GS_RA) > HUB_GS]
  d <- merge(d, cpg_pos, by = "cpg", all.x = TRUE)
  log(sprintf("%s: %d hub CpGs (|kME|>%.2f & |GS|>%.2f) across %d modules; top module %s: %d of %d CpGs are hubs", sx, sum(d$is_hub), HUB_KME, HUB_GS, uniqueN(d[module != "grey", module]), TOP_MODULE[[sx]], sum(d$is_hub & d$module == TOP_MODULE[[sx]]), sum(d$module == TOP_MODULE[[sx]])))
  d[order(module, -abs(kME_own))]
}))
fwrite(hub_all, file.path(DIR$tab, "wgcna_kme_gs_all_cpgs.csv"))
fwrite(hub_all[is_hub == TRUE][order(sex, module, -abs(kME_own))], file.path(DIR$tab, "wgcna_hub_cpgs.csv"))
for (sx in names(S)) {
  d <- hub_all[sex == sx & module == TOP_MODULE[[sx]]]
  fwrite(d[order(-abs(kME_own))], file.path(DIR$tab, sprintf("wgcna_hub_cpgs_%s_%s_module.csv", sx, TOP_MODULE[[sx]])))
  p <- ggplot(d, aes(x = kME_own, y = GS_RA, colour = is_hub)) + geom_point(alpha = 0.5, size = 1.2) +
    geom_vline(xintercept = c(-HUB_KME, HUB_KME), linetype = "dashed") + geom_hline(yintercept = c(-HUB_GS, HUB_GS), linetype = "dashed") +
    scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = TOP_MODULE[[sx]]), name = "hub") +
    labs(x = sprintf("module membership kME (%s module, %s)", TOP_MODULE[[sx]], sx), y = "CpG significance for RA (cor with RA status)") + theme_bw(base_size = 11)
  ggsave(file.path(DIR$fig, sprintf("wgcna_kme_vs_gs_%s_%s_module.png", sx, TOP_MODULE[[sx]])), p, width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res)
}
hub_summary <- hub_all[module != "grey", .(n_cpgs = .N, n_hubs = sum(is_hub), mean_abs_GS = round(mean(abs(GS_RA)), 3)), by = .(sex, module)][order(sex, -n_hubs)]
fwrite(hub_summary, file.path(DIR$tab, "wgcna_hub_summary_by_module.csv"))

## ---- 2. cross-sex module preservation --------------------------------------
common <- intersect(colnames(S$female$datExpr), colnames(S$male$datExpr))
log(sprintf("module preservation on %d probes common to both networks, %d permutations, maxModuleSize=%d", length(common), N_PERM, MAX_MOD))
multiExpr <- list(female = list(data = S$female$datExpr[, common]), male = list(data = S$male$datExpr[, common]))
multiColor <- list(female = S$female$colors[match(common, colnames(S$female$datExpr))], male = S$male$colors[match(common, colnames(S$male$datExpr))])
set.seed(PARAM$seed)
mp <- modulePreservation(multiExpr, multiColor, referenceNetworks = c(1, 2), nPermutations = N_PERM, networkType = "signed",
                         maxModuleSize = MAX_MOD, maxGoldModuleSize = MAX_MOD, randomSeed = PARAM$seed, quickCor = 0, verbose = 1,
                         savePermutedStatistics = FALSE)
pres <- rbindlist(lapply(c("female", "male"), function(ref) {
  test <- setdiff(c("female", "male"), ref)
  Z <- mp$preservation$Z[[paste0("ref.", ref)]][[paste0("inColumnsAlsoPresentIn.", test)]]
  O <- mp$preservation$observed[[paste0("ref.", ref)]][[paste0("inColumnsAlsoPresentIn.", test)]]
  data.table(reference = ref, test = test, module = rownames(Z), moduleSize = Z$moduleSize, Zsummary = round(Z$Zsummary.pres, 2),
             Zdensity = round(Z$Zdensity.pres, 2), Zconnectivity = round(Z$Zconnectivity.pres, 2), medianRank = O$medianRank.pres)
}))
pres[, preservation := fifelse(module %in% c("grey", "gold"), "reference set", fifelse(Zsummary > 10, "strong (Z>10)", fifelse(Zsummary > 2, "moderate (2<Z<=10)", "none (Z<=2)")))]
fwrite(pres[order(reference, -Zsummary)], file.path(DIR$tab, "wgcna_module_preservation_cross_sex.csv")); print(pres[order(reference, -Zsummary)])
saveRDS(mp, file.path(DIR$proc, "wgcna_module_preservation.rds"))
pd <- pres[!module %in% c("grey", "gold")]
p <- ggplot(pd, aes(x = moduleSize, y = Zsummary, label = module)) + geom_hline(yintercept = 2, linetype = "dashed", colour = "grey50") + geom_hline(yintercept = 10, linetype = "dashed", colour = "firebrick") +
  geom_point(aes(colour = module), size = 3) + geom_text(vjust = -0.8, size = 2.6) + scale_colour_identity() + scale_x_log10() +
  facet_wrap(~ paste(reference, "modules in", test, "network")) + labs(x = "module size (CpGs, capped at 1,000)", y = "preservation Zsummary") + theme_bw(base_size = 11)
ggsave(file.path(DIR$fig, "wgcna_module_preservation_cross_sex.png"), p, width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res)
log("DONE")
