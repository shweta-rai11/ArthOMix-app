#!/usr/bin/env Rscript
# 00_pre_specify_gene_sets.R -- fixes the test gene sets from the DISCOVERY analyses (whole blood, unpaired, RA vs
# control) BEFORE the paired GSE138747 data are opened. Written once; later scripts only read it.
#   A      DEG + DMR in both sexes, same expression AND DMR direction in F and M (112)
#   A_core A, non-MHC, DEG robust to cell-composition adjustment in both sexes (19)
#   B      DEG in both sexes (same direction), NO significant DMR in either sex        -> transcriptomics-only
#   C      DMR in both sexes (same direction), NOT a DEG in either sex                 -> methylation-only
# Discovery CpGs for A: the CpGs inside the gene's significant DMR(s) in either sex; expected sign of the
# within-person methylation-expression association = -1 if DMR and expression move in opposite directions, else +1.
suppressMessages(library(data.table))
fread <- function(f, ...) data.table::fread(text = readLines(f, warn = FALSE), ...)
Q4 <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q4_cross_Omics_sexstratified_COPY"
B  <- file.path(Q4, "CROSS_OMICS_BIOMARKERS", "TABLE"); OUT <- file.path(Q4, "MULTIOMICS", "TABLE")
a155 <- fread(file.path(Q4, "CROSS_OMICS_155_DEG_DMR_both_sexes.csv"))
m    <- fread(file.path(B, "MASTER_cross_omics_gene_by_sex.csv"))[X_both_measured == TRUE]
cpg  <- fread(file.path(B, "CROSS_OMICS_CpG_level_evidence.csv"))
w <- dcast(m, gene + MHC ~ sex, value.var = c("E_DEG", "E_logFC", "M_DMR", "M_DMR_dir"))
A  <- a155[concordant_both_sexes == TRUE, .(gene, MHC, expr_dir = sign(E_logFC_F), dmr_dir = fifelse(M_DMR_dir_F == "hyper", 1, -1),
                                            celladj_robust_both)]
A[, expected_sign := expr_dir * dmr_dir]
sets <- rbindlist(list(
  A[, .(set = "A", gene, MHC, expr_dir, dmr_dir, expected_sign)],
  A[celladj_robust_both %in% TRUE & MHC == FALSE, .(set = "A_core", gene, MHC, expr_dir, dmr_dir, expected_sign)],
  w[E_DEG_female & E_DEG_male & sign(E_logFC_female) == sign(E_logFC_male) & !M_DMR_female & !M_DMR_male,
    .(set = "B", gene, MHC, expr_dir = sign(E_logFC_female), dmr_dir = NA_real_, expected_sign = NA_real_)],
  w[M_DMR_female & M_DMR_male & M_DMR_dir_female == M_DMR_dir_male & M_DMR_dir_female != "mixed" & !E_DEG_female & !E_DEG_male,
    .(set = "C", gene, MHC, expr_dir = NA_real_, dmr_dir = fifelse(M_DMR_dir_female == "hyper", 1, -1), expected_sign = NA_real_)]))
fwrite(sets, file.path(OUT, "00_pre_specified_gene_sets.csv"))
## discovery CpGs: every 450K CpG inside a significant DMRcate DMR (either sex) that is linked to the gene, either by a
## CpG annotated to the gene lying in it or by DMRcate's overlapping.genes label (same linkage as the master table)
ME  <- file.path(dirname(Q4), "Research_Q3_METHYLOMICS_sexstratified_COPY", "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE")
c2g <- readRDS(file.path(B, "cpg_gene_map.rds"))
suppressMessages(library(IlluminaHumanMethylation450kanno.ilmn12.hg19))
ann <- as.data.table(as.data.frame(getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)[, c("chr", "pos")]), keep.rownames = "cpg")
cpos <- ann[, .(cpg, chr, start = pos, end = pos)]; setkey(cpos, chr, start, end)
tg <- unique(sets[set %in% c("A", "A_core", "C"), gene])
dmr_cpgs <- rbindlist(lapply(c("female", "male"), function(sx) {
  d <- fread(file.path(ME, sprintf("dmr_%s_full.csv", sx)))[dmr_fdr < 0.05]
  d[, dmr_id := sprintf("%s:%d-%d", seqnames, start, end)]
  k <- d[, .(chr = seqnames, start, end, dmr_id, meandiff, overlapping.genes)]; setkey(k, chr, start, end)
  ov <- foverlaps(cpos, k, nomatch = NULL)[, .(cpg, dmr_id, meandiff, overlapping.genes)]
  lab <- ov[, .(gene = trimws(unlist(strsplit(overlapping.genes, ",")))), by = .(cpg, dmr_id, meandiff)]
  ann_link <- merge(ov[, .(cpg, dmr_id, meandiff)], c2g[, .(cpg, gene)], by = "cpg")
  linked <- unique(rbind(lab, ann_link, use.names = TRUE)[gene %in% tg, .(gene, dmr_id, meandiff)])
  merge(linked, ov[, .(cpg, dmr_id)], by = "dmr_id", allow.cartesian = TRUE)[, sex := sx]
}))
dmr_cpgs <- dmr_cpgs[, .(sexes = paste(sort(unique(sex)), collapse = "+"), dmr_meandiff = mean(meandiff)), by = .(gene, cpg)]
dmr_cpgs <- merge(dmr_cpgs, unique(c2g[, .(cpg, region = paste(region, collapse = "/"), promoter = any(promoter)), by = .(cpg, gene)])[, .(cpg, gene, region, promoter)],
                  by = c("cpg", "gene"), all.x = TRUE)
dmr_cpgs <- merge(dmr_cpgs, ann, by = "cpg")
fwrite(dmr_cpgs, file.path(OUT, "00_discovery_DMR_cpgs.csv"))
cat("genes without discovery CpGs:", paste(setdiff(tg, dmr_cpgs$gene), collapse = ", "), "\n")
print(sets[, .N, by = set]); cat("discovery DMR CpGs:", nrow(dmr_cpgs), "| genes: A", uniqueN(dmr_cpgs[gene %in% sets[set == "A", gene], gene]), "/ C", uniqueN(dmr_cpgs[gene %in% sets[set == "C", gene], gene]), "\n")
cat("set A expected sign: negative (opposite)", sum(A$expected_sign < 0), "| positive (same)", sum(A$expected_sign > 0), "\n")
