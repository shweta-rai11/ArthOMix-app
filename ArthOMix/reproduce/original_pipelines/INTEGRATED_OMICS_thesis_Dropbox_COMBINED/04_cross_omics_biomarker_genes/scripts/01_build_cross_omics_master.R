#!/usr/bin/env Rscript
# 01_build_cross_omics_master.R -- gene x sex cross-omics evidence table built from the CURRENT
# transcriptomics (Q2 COPY, 2026-09-15) and methylomics (Q3 COPY, 2026-09-21) outputs.
# Every layer is read from the stage table that owns it; nothing is re-estimated here.
# CpG -> gene mapping is done once (Illumina UCSC_RefGene + ChAMP probe.features) and every
# gene symbol on both sides is harmonised to the current HGNC symbol (org.Hs.eg.db).
suppressMessages({
  library(data.table); library(org.Hs.eg.db); library(ChAMPdata)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
# Dropbox file-provider files can fail data.table's memory map, so read everything as text
fread <- function(f, ...) data.table::fread(text = readLines(f, warn = FALSE), ...)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")

TH  <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/Thesis_chapters"
TR  <- file.path(TH, "Research_Q2_TRANSCRIPTOMICS_sexstratified_COPY")
ME  <- file.path(TH, "Research_Q3_METHYLOMICS_sexstratified_COPY")
Q4  <- file.path(TH, "Research_Q4_cross_Omics_sexstratified_COPY")
OUT <- file.path(Q4, "CROSS_OMICS_BIOMARKERS", "TABLE"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
tt  <- function(stage, f) file.path(TR, stage, "TABLE", f)
mt  <- function(stage, f) file.path(ME, stage, "TABLE", f)
SEX <- c("female", "male"); TOP <- c(female = "blue", male = "darkgrey")
PROM <- c("TSS1500", "TSS200", "5'UTR", "1stExon")

## ---- 1. symbol harmonisation ---------------------------------------------------------
cur_sym <- keys(org.Hs.eg.db, "SYMBOL")
al <- as.data.table(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys(org.Hs.eg.db, "ALIAS"), "SYMBOL", "ALIAS")))
al <- al[, .(n = uniqueN(SYMBOL), s = SYMBOL[1]), by = ALIAS][n == 1]            # unambiguous aliases only
harm <- function(x) {
  x <- trimws(as.character(x)); x[is.na(x)] <- ""
  i <- x != "" & !(x %in% cur_sym) & x %in% al$ALIAS
  x[i] <- al$s[match(x[i], al$ALIAS)]; x
}

## ---- 2. CpG -> gene map (long) ---------------------------------------------------------
ann <- as.data.table(as.data.frame(getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)), keep.rownames = "cpg")
ann <- ann[, .(cpg, chr, pos, UCSC_RefGene_Name, UCSC_RefGene_Group, island = Relation_to_Island)]
il <- ann[UCSC_RefGene_Name != "", .(gene = strsplit(UCSC_RefGene_Name, ";")[[1]], grp = strsplit(UCSC_RefGene_Group, ";")[[1]]), by = cpg]
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- as.data.table(get("probe.features"), keep.rownames = "cpg")
ch <- pf[!is.na(gene) & gene != "", .(cpg, gene = as.character(gene), grp = as.character(feature))]
c2g <- rbind(il, ch)[, gene := harm(gene)][gene != ""]
c2g <- c2g[, .(region = paste(sort(unique(grp)), collapse = "/")), by = .(cpg, gene)]
c2g[, promoter := grepl(paste(PROM, collapse = "|"), region)]
c2g <- merge(c2g, ann[, .(cpg, chr, pos, island)], by = "cpg")
saveRDS(c2g, file.path(Q4, "CROSS_OMICS_BIOMARKERS", "TABLE", "cpg_gene_map.rds"))
log("CpG-gene map: %d pairs, %d CpGs, %d genes", nrow(c2g), uniqueN(c2g$cpg), uniqueN(c2g$gene))
cpos <- ann[, .(cpg, chr, start = pos, end = pos)]; setkey(cpos, chr, start, end)

collapse <- function(x) paste(unique(x[!is.na(x) & x != ""]), collapse = ";")

## ---- 3. transcriptomics layers (per sex) -------------------------------------------------
wg  <- fread(tt("03_WGCNA", "WGCNA_05_gene_module_assignment.csv"))[, gene := harm(gene)]
wg  <- wg[, .SD[1], by = gene]
ecol_all <- fread(tt("05_MENDELIAN_RANDOMISATION", "COLOC_results.csv"))[, gene := harm(gene)]
inter <- fread(tt("11_SEX_INTERACTION_TESTING", "DEG_interaction_full.csv"))[, gene := harm(gene)][, .SD[which.min(interaction_FDR)], by = gene]
coefs <- tryCatch(fread(tt("07_MACHINE_LEARNING", "mr_final_coefs_bysex.csv")), error = function(e) NULL)

tr_layer <- function(sx) {
  S <- tools::toTitleCase(sx)
  d <- fread(tt("02_DIFFERENTIAL_GENE_EXPRESSION", sprintf("DEG_%s_full.csv", sx)))[, gene := harm(gene)]
  d <- d[order(adj.P.Val)][, .SD[1], by = gene]
  d <- d[, .(gene, E_logFC = logFC, E_DEG_FDR = adj.P.Val, E_DEG_dir = dir, E_DEG = sig %in% TRUE)]            # pipeline definition: FDR<0.05 & |logFC| floor (5131 F / 5820 M)
  d <- merge(d, wg[, .(gene, E_module = module, E_kME = kME_own, E_GS_RA = GS_RA, E_disease_module = is_disease_module)], by = "gene", all.x = TRUE)
  cand <- fread(tt("04_CANDIDATE_GENE", sprintf("candidates_%s_disease.csv", sx)))[, gene := harm(gene)]
  d[, E_NET := gene %in% cand$gene]                                                # DEG n disease module (2045 F / 2079 M)
  mr <- fread(tt("05_MENDELIAN_RANDOMISATION", sprintf("MR_causal_FDR_%s.csv", sx)))[, gene := harm(gene)]
  mr <- mr[order(FDR_stratum)][, .SD[1], by = gene]
  tested <- unique(harm(fread(tt("05_MENDELIAN_RANDOMISATION", sprintf("MR_%s_TABLE2_results_allmethods.csv", sx)))$gene))
  d[, E_MR_tested := gene %in% tested]
  d <- merge(d, mr[, .(gene, E_MR_OR = OR, E_MR_FDR = FDR_stratum, E_MR_method = method, E_MR_MHC = MHC_gene)], by = "gene", all.x = TRUE)
  d[, E_MR := !is.na(E_MR_FDR) & E_MR_FDR < 0.05]
  d <- merge(d, ecol_all[, .(gene, E_coloc_PP4 = PP4, E_coloc_PP4_cons = PP4_cons, E_coloc_verdict = coloc_verdict)], by = "gene", all.x = TRUE)
  fs <- harm(fread(tt("06_FEATURE_SELECTION", sprintf("mr_fs_consensus_%s.csv", sx)))$gene)
  bym <- fread(tt("06_FEATURE_SELECTION", sprintf("mr_fs_selected_bymethod_%s.csv", sx)))[, gene := harm(gene)][, .(E_FS_methods = paste(sort(unique(method)), collapse = "+")), by = gene]
  d <- merge(d, bym, by = "gene", all.x = TRUE); d[, E_FS := gene %in% fs]
  if (!is.null(coefs)) d[, E_final_model := gene %in% harm(coefs[sex == S & term != "(Intercept)" & coef != 0, term])]
  d <- merge(d, inter[, .(gene, sexint_FDR = interaction_FDR, sexint_pattern = pattern)], by = "gene", all.x = TRUE)
  d[, sex := sx]
  log("%s transcriptomics: %d genes, DEG %d, DEGnWGCNA %d, eQTL-MR %d, FS %d", sx, nrow(d), sum(d$E_DEG), sum(d$E_NET), sum(d$E_MR), sum(d$E_FS))
  d
}

## ---- 4. methylomics layers (per sex) -----------------------------------------------------
wk   <- fread(mt("06_WGCNA", "wgcna_kme_gs_all_cpgs.csv"))[, gene := NULL]   # gene re-mapped via c2g
ext  <- fread(file.path(Q4, "cross_Omics_Sexstratified_COPY", "results", "mr_stage_eqtl_significant_genes_mqtl_mr.csv"))
ext  <- merge(ext[, .(cpg, ext_OR = OR, ext_FDR = FDR, ext_steiger = steiger_dir)], c2g[, .(cpg, gene)], by = "cpg", allow.cartesian = TRUE)
ext[, ext_credible := ext_FDR < 0.05 & ext_steiger %in% TRUE]
ext_g <- ext[order(-ext_credible, ext_FDR)][, .(M_MRext_cpg = cpg[1], M_MRext_OR = ext_OR[1], M_MRext_FDR = ext_FDR[1],
                                                M_MRext_credible = any(ext_credible), M_MRext_n_tested = uniqueN(cpg)), by = gene]
steig <- fread(mt("08_MENDELIAN_RANDOMISATION", "mr_screen_steiger.csv"))[, .(steiger = all(steiger_dir)), by = cpg]
mcol  <- fread(mt("08_MENDELIAN_RANDOMISATION", "coloc_results.csv"))

me_layer <- function(sx) {
  SX <- toupper(sx); sx1 <- toupper(substr(sx, 1, 1))
  ## DMP (bacon-calibrated SVA model: the primary DMP stage)
  dmp <- fread(mt("04_DIFFERENTIAL_METHYLATION_SVA", sprintf("dmp_%s_full.csv", sx)), select = c("cpg", "dbeta", "p_bacon", "fdr_bacon"))
  g <- merge(c2g, dmp, by = "cpg")
  gd <- g[order(p_bacon)][, .(M_n_cpgs_tested = .N, M_DMP_best_cpg = cpg[1], M_DMP_best_region = region[1], M_DMP_best_dbeta = dbeta[1],
                              M_DMP_best_FDR = fdr_bacon[1], M_n_DMP_FDR05 = sum(fdr_bacon < 0.05)), by = gene]
  gd[, M_DMP := M_n_DMP_FDR05 > 0]
  ## DMR (DMRcate, dmr_fdr < 0.05: the regions used by 07_MODULE_DMR_CONVERGENCE)
  dmr <- fread(mt("05_DIFFERENTIALLY_METHYLATED_REGIONS", sprintf("dmr_%s_full.csv", sx)))[dmr_fdr < 0.05]
  dmr[, dmr_id := sprintf("%s:%d-%d", seqnames, start, end)]
  dk <- dmr[, .(chr = seqnames, start, end, dmr_id, meandiff, dmr_fdr, no.cpgs, overlapping.genes)]; setkey(dk, chr, start, end)
  cin <- foverlaps(cpos, dk, nomatch = NULL)[, .(cpg, dmr_id)]
  gdm <- unique(rbind(merge(c2g[, .(cpg, gene)], cin, by = "cpg")[, .(gene, dmr_id)],
                      dmr[, .(gene = harm(trimws(unlist(strsplit(overlapping.genes, ",")))), dmr_id = rep(dmr_id, lengths(strsplit(overlapping.genes, ","))))][gene != ""]))
  gdm <- merge(gdm, dmr[, .(dmr_id, meandiff, dmr_fdr, no.cpgs)], by = "dmr_id")
  gdm <- gdm[order(dmr_fdr, -abs(meandiff))][, .(M_n_sig_DMR = .N, M_DMR_best = dmr_id[1], M_DMR_meandiff = meandiff[1], M_DMR_FDR = dmr_fdr[1],
                    M_DMR_dir = if (all(meandiff > 0)) "hyper" else if (all(meandiff < 0)) "hypo" else "mixed"), by = gene]
  gdm[, M_DMR := TRUE]
  ## dmrff (stringent sensitivity)
  ff <- fread(mt("05_DIFFERENTIALLY_METHYLATED_REGIONS", sprintf("dmrff_%s_significant.csv", sx)))
  ffg <- unique(c(harm(unlist(strsplit(ff$genes, "[;,]\\s*"))), c2g[cpg %in% unlist(strsplit(ff$cpgs, ";")), gene]))
  ## WGCNA network + module x DMR pool
  w <- merge(wk[sex == sx], c2g[, .(cpg, gene)], by = "cpg", allow.cartesian = TRUE)
  gw <- w[, .(M_n_network_cpgs = uniqueN(cpg), M_n_top_module_cpgs = uniqueN(cpg[module == TOP[[sx]]]),
              M_top_module_max_kME = suppressWarnings(max(kME_own[module == TOP[[sx]]])), M_n_hub_cpgs = uniqueN(cpg[is_hub == TRUE])), by = gene]
  gw[!is.finite(M_top_module_max_kME), M_top_module_max_kME := NA]
  pool <- fread(file.path(ME, "07_MODULE_DMR_CONVERGENCE", "TABLE", sprintf("%s_module_x_dmr_common_probes_%s.csv", TOP[[sx]], sx)))$cpg
  hubs <- wk[sex == sx & is_hub == TRUE, cpg]
  gp <- c2g[cpg %in% pool, .(M_n_pool_cpgs = uniqueN(cpg), M_pool_cpgs = collapse(cpg), M_n_pool_hub = uniqueN(cpg[cpg %in% hubs])), by = gene]
  ## mQTL-MR screen of the pool (08)
  mr <- merge(fread(mt("08_MENDELIAN_RANDOMISATION", sprintf("mr_screen_estimates_%s.csv", sx)))[, .(cpg, OR, FDR_stratum, in_MHC)], steig, by = "cpg", all.x = TRUE)
  mr <- merge(mr, c2g[, .(cpg, gene)], by = "cpg", allow.cartesian = TRUE)
  gm <- mr[order(FDR_stratum)][, .(M_MR_tested = TRUE, M_MR_cpg = cpg[1], M_MR_OR = OR[1], M_MR_FDR = FDR_stratum[1], M_MR_steiger = steiger[1]), by = gene]
  gm[, M_MR := M_MR_FDR < 0.05]
  cc <- merge(mcol[grepl(sx, sex) & status == "tested", .(cpg, PP.H4, verdict)], c2g[, .(cpg, gene)], by = "cpg")
  gc <- cc[order(-PP.H4)][, .(M_coloc_PP4 = PP.H4[1], M_coloc_verdict = verdict[1]), by = gene]
  ## feature selection
  f1 <- fread(mt("10_DIAGNOSTIC_CLASSIFICATION", sprintf("Figure1_%s_panel_cpgs.csv", SX)))
  f1 <- merge(f1[, .(cpg, n_votes)], c2g[, .(cpg, gene)], by = "cpg")[, .(M_FS_moduleDMR_votes = max(n_votes), M_FS_cpgs = collapse(cpg)), by = gene]
  cons_mr <- c2g[cpg %in% fread(mt("09a_FEATURE_SELECTION_LASSO_RF_SVMRFE", sprintf("consensus_features_%s.csv", sx)))$cpg, unique(gene)]
  ## assemble
  d <- Reduce(function(a, b) merge(a, b, by = "gene", all = TRUE), list(gd, gdm, gw, gp, gm, gc, f1))
  for (v in c("M_DMP", "M_DMR", "M_MR_tested", "M_MR")) set(d, which(is.na(d[[v]])), v, FALSE)
  for (v in c("M_n_sig_DMR", "M_n_pool_cpgs", "M_n_pool_hub")) set(d, which(is.na(d[[v]])), v, 0L)
  d[, M_dmrff := gene %in% ffg]
  d[, M_NET := M_n_pool_cpgs > 0]
  d[, M_FS_moduleDMR := !is.na(M_FS_moduleDMR_votes)]
  d[, M_FS_MRpool := gene %in% cons_mr]
  d[, sex := sx]
  log("%s methylomics: %d genes, DMP %d, DMR %d, pool %d, mQTL-MR %d, FS(moduleDMR majority) %d", sx, nrow(d), sum(d$M_DMP), sum(d$M_DMR), sum(d$M_NET), sum(d$M_MR), sum(d$M_FS_moduleDMR))
  d
}

## ---- 5. join, cross-omics flags, tiers ---------------------------------------------------
master <- rbindlist(lapply(SEX, function(sx) {
  e <- tr_layer(sx); m <- me_layer(sx)
  d <- merge(e, m, by = c("gene", "sex"), all = TRUE)
  d <- merge(d, ext_g, by = "gene", all.x = TRUE)
  d[, E_measured := !is.na(E_DEG_FDR)]; d[, M_measured := !is.na(M_n_cpgs_tested)]
  for (v in c("E_DEG", "E_NET", "E_MR", "E_FS", "E_MR_tested", "M_MRext_credible", "M_dmrff", "M_NET", "M_FS_moduleDMR", "M_FS_MRpool",
              "M_DMP", "M_DMR", "M_MR", "M_MR_tested")) set(d, which(is.na(d[[v]])), v, FALSE)
  d
}), fill = TRUE)

master[, M_MR_any := M_MR | M_MRext_credible]
master[, X_both_measured := E_measured & M_measured]
master[, X_network := E_NET & M_NET]                                   # DEGnWGCNA  n  DMRnWGCNA
master[, X_DEG_DMR := E_DEG & M_DMR]
master[, X_causal_both := E_MR & M_MR_any]
master[, X_direction := fifelse(!E_DEG | !M_DMR, NA_character_,
           fifelse(M_DMR_dir == "mixed", "mixed DMRs",
             fifelse((M_DMR_dir == "hyper") == (E_logFC < 0), "inverse (methylation up, expression down or reverse)", "same direction")))]
master[, evidence_n := E_DEG + E_NET + E_MR + E_FS + M_DMP + M_DMR + M_NET + M_MR_any + (M_FS_moduleDMR | M_FS_MRpool)]
master[, tier := fcase(
  X_causal_both & E_DEG & M_DMR,                     "T1 causal in both layers + DEG + DMR",
  X_causal_both | ((E_MR | M_MR_any) & X_DEG_DMR),    "T2 causal in one/both layers + observational support",
  X_network,                                         "T3 network convergence (DEGnWGCNA n DMRnWGCNA)",
  X_DEG_DMR,                                         "T4 DEG + significant DMR",
  default = "")]
xmhc <- c2g[chr == "chr6" & pos >= 25.5e6 & pos <= 33.5e6, unique(gene)]              # extended MHC, hg19
master[, MHC := gene %in% xmhc | E_MR_MHC %in% TRUE]
master[, eQTL_coloc_support := fcase(grepl("DISTINCT|UNRELIABLE", E_coloc_verdict), "not supported (distinct variants / MHC unreliable)",
                                     grepl("COLOCALISED|SUGGESTIVE", E_coloc_verdict), "supportive",
                                     !is.na(E_coloc_verdict), "inconclusive", default = NA_character_)]
setcolorder(master, c("gene", "sex", "tier", "MHC", "eQTL_coloc_support", "evidence_n", "X_both_measured", "X_network", "X_DEG_DMR", "X_causal_both", "X_direction"))
master <- master[E_measured | M_DMR | M_NET | M_MR_any | M_FS_moduleDMR | M_FS_MRpool | M_DMP]
setorder(master, sex, tier, -evidence_n, E_DEG_FDR)
master[tier == "", tier := "none"]
fwrite(master, file.path(OUT, "MASTER_cross_omics_gene_by_sex.csv"))
short <- master[tier != "none"]
fwrite(short, file.path(OUT, "CROSS_OMICS_BIOMARKER_SHORTLIST.csv"))

## ---- 6. CpG-level evidence for shortlisted genes -----------------------------------------
cpg_tab <- rbindlist(lapply(SEX, function(sx) {
  gs <- short[sex == sx, gene]
  dmp <- fread(mt("04_DIFFERENTIAL_METHYLATION_SVA", sprintf("dmp_%s_full.csv", sx)), select = c("cpg", "dbeta", "p_bacon", "fdr_bacon"))
  dmr <- fread(mt("05_DIFFERENTIALLY_METHYLATED_REGIONS", sprintf("dmr_%s_full.csv", sx)))[dmr_fdr < 0.05]
  dk <- dmr[, .(chr = seqnames, start, end, dmr_id = sprintf("%s:%d-%d", seqnames, start, end), dmr_meandiff = meandiff, dmr_fdr)]; setkey(dk, chr, start, end)
  cin <- foverlaps(cpos, dk, nomatch = NULL)[, .(cpg, dmr_id, dmr_meandiff, dmr_fdr)]
  pool <- fread(file.path(ME, "07_MODULE_DMR_CONVERGENCE", "TABLE", sprintf("%s_module_x_dmr_common_probes_%s.csv", TOP[[sx]], sx)))$cpg
  mr <- fread(mt("08_MENDELIAN_RANDOMISATION", sprintf("mr_screen_estimates_%s.csv", sx)))[, .(cpg, mQTL_MR_OR = OR, mQTL_MR_FDR = FDR_stratum)]
  x <- c2g[gene %in% gs]
  x <- merge(x, dmp, by = "cpg", all.x = TRUE); x <- merge(x, cin, by = "cpg", all.x = TRUE)
  x <- merge(x, wk[sex == sx, .(cpg, module, kME = kME_own, GS_RA, is_hub)], by = "cpg", all.x = TRUE)
  x <- merge(x, mr, by = "cpg", all.x = TRUE); x <- merge(x, ext[, .(cpg, ext_OR, ext_FDR, ext_credible)][, .SD[1], by = cpg], by = "cpg", all.x = TRUE)
  x[, in_pool := cpg %in% pool]
  x <- x[!is.na(dmr_id) | in_pool | !is.na(mQTL_MR_FDR) | ext_credible %in% TRUE | fdr_bacon < 0.05]
  x[, sex := sx]; x
}))
setcolorder(cpg_tab, c("sex", "gene", "cpg", "chr", "pos", "region", "promoter", "island"))
setorder(cpg_tab, sex, gene, pos)
fwrite(cpg_tab, file.path(OUT, "CROSS_OMICS_CpG_level_evidence.csv"))

## ---- 7. summary ------------------------------------------------------------------------
sm <- master[, .(genes = .N, both_measured = sum(X_both_measured), DEG = sum(E_DEG), DEG_WGCNA = sum(E_NET), eQTL_MR = sum(E_MR),
                 DMP = sum(M_DMP), DMR = sum(M_DMR), DMR_WGCNA = sum(M_NET), mQTL_MR_any = sum(M_MR_any),
                 X_network = sum(X_network), X_DEG_DMR = sum(X_DEG_DMR), X_causal_both = sum(X_causal_both),
                 T1 = sum(startsWith(tier, "T1")), T2 = sum(startsWith(tier, "T2")), T3 = sum(startsWith(tier, "T3")), T4 = sum(startsWith(tier, "T4"))), by = sex]
fwrite(sm, file.path(OUT, "CROSS_OMICS_summary_counts.csv")); print(sm)
for (sx in SEX) { log("%s T1: %s", sx, paste(master[sex == sx & startsWith(tier, "T1"), gene], collapse = ", "))
                  log("%s T2: %s", sx, paste(master[sex == sx & startsWith(tier, "T2"), gene], collapse = ", ")) }
log("DONE -> %s", OUT)
