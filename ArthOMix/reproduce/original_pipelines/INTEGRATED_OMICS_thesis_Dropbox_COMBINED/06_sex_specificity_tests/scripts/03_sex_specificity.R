#!/usr/bin/env Rscript
# 03_sex_specificity.R -- is any cross-omics signal sex-specific? Sex-specificity is judged ONLY by a
# sex x disease interaction test; "significant in one sex, not the other" is not evidence of a sex
# difference (difference in significance != significant difference).
#   Part 1  the 39 cross-omics genes: interaction tests at expression, CpG and region level, BH-corrected
#           across the 39 genes (a pre-specified candidate set) instead of genome-wide.
#   Part 2  genome-wide discovery: genes with a significant expression x sex interaction that also carry
#           methylation evidence, and genes with a methylation x sex interaction that also carry
#           expression evidence.
suppressMessages(library(data.table))
fread <- function(f, ...) data.table::fread(text = readLines(f, warn = FALSE), ...)   # Dropbox-safe read
TH  <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/Thesis_chapters"
Q4  <- file.path(TH, "Research_Q4_cross_Omics_sexstratified_COPY")
B   <- file.path(Q4, "CROSS_OMICS_BIOMARKERS", "TABLE")
TR  <- file.path(TH, "Research_Q2_TRANSCRIPTOMICS_sexstratified_COPY")
ME  <- file.path(TH, "Research_Q3_METHYLOMICS_sexstratified_COPY")

c2g <- readRDS(file.path(B, "cpg_gene_map.rds"))
m   <- fread(file.path(B, "MASTER_cross_omics_gene_by_sex.csv"))
b39 <- fread(file.path(Q4, "CROSS_OMICS_39_BIOMARKERS.csv"))
cpg <- fread(file.path(B, "CROSS_OMICS_CpG_level_evidence.csv"))
harm_map <- unique(m[, .(gene)])                                          # master genes are already HGNC-harmonised

## ---- interaction inputs --------------------------------------------------------------------
ei <- fread(file.path(TR, "11_SEX_INTERACTION_TESTING", "TABLE", "DEG_interaction_full.csv"))
# symbols in this table are the array's; harmonise through the master (same harm() as script 01)
suppressMessages(library(org.Hs.eg.db))
cur <- keys(org.Hs.eg.db, "SYMBOL")
al  <- as.data.table(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys(org.Hs.eg.db, "ALIAS"), "SYMBOL", "ALIAS")))[, .(n = uniqueN(SYMBOL), s = SYMBOL[1]), by = ALIAS][n == 1]
harm <- function(x) { x <- trimws(x); i <- !(x %in% cur) & x %in% al$ALIAS; x[i] <- al$s[match(x[i], al$ALIAS)]; x }
ei[, gene := harm(gene)]; ei <- ei[order(interaction_P)][, .SD[1], by = gene]

di <- fread(file.path(ME, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "dmp_interaction_sva_full.csv"),
            select = c("cpg", "dbeta_female", "dbeta_male", "p_bacon", "fdr_bacon"))
di <- merge(di, c2g[, .(cpg, gene, promoter)], by = "cpg")
ri <- fread(file.path(ME, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", "dmrff_interaction_SVA_full.csv"))
# dmrff candidate regions are built from CpGs already selected for small interaction p, so a raw region p is
# anti-conservative; the region layer is judged ONLY by dmrff's own genome-wide BH q (over number.tests).
ri <- ri[, .(gene = harm(unlist(strsplit(genes, "[;,]\\s*")))), by = .(id = sprintf("%s:%d-%d", chr, start, end), p_region, q_bh_alltests, dbeta_female, dbeta_male)][gene != ""]

## gene-level methylation interaction: min CpG p, Bonferroni-corrected within the gene (n CpGs)
meth_gene <- function(d) d[order(p_bacon)][, .(n = .N, cpg = cpg[1], p_min = p_bacon[1], p_gene = pmin(1, p_bacon[1] * .N),
                                              dbF = dbeta_female[1], dbM = dbeta_male[1], fdr_genomewide = fdr_bacon[1]), by = gene]

## ---- Part 1: the 39 --------------------------------------------------------------------------
g39 <- b39$gene
x <- data.table(gene = g39, found_in = b39$found_in, tier_female = b39$tier_female, tier_male = b39$tier_male, MHC = b39$MHC)
x <- merge(x, ei[, .(gene, logFC_F = female_logFC, FDR_F = female_FDR, logFC_M = male_logFC, FDR_M = male_FDR,
                     expr_int_logFC = interaction_logFC, expr_int_P = interaction_P, expr_int_FDR_genome = interaction_FDR,
                     expr_int_FDR_celladj_genome = interaction_FDR_celladj, expr_pattern = pattern)], by = "gene", all.x = TRUE)
ma <- meth_gene(di[gene %in% g39])                                             # all CpGs of the gene
setnames(ma, c("gene", "meth_n_cpgs", "meth_int_cpg", "meth_int_pmin", "meth_int_P", "meth_int_dbeta_F", "meth_int_dbeta_M", "meth_int_FDR_genome"))
dm_cpgs <- unique(cpg[gene %in% g39 & !is.na(dmr_id), .(gene, cpg)])            # CpGs inside the gene's significant DMR(s), either sex
md <- meth_gene(merge(di[, !"gene"], dm_cpgs, by = "cpg"))[, .(gene, dmr_cpg_n = n, dmr_int_cpg = cpg, dmr_int_P = p_gene)]
rr <- ri[gene %in% g39][order(q_bh_alltests)][, .(region_int_id = id[1], region_int_P_raw = p_region[1], region_int_q_genome = q_bh_alltests[1]), by = gene]
x <- Reduce(function(a, b) merge(a, b, by = "gene", all.x = TRUE), list(x, ma, md, rr))
dmrF <- m[sex == "female", .(gene, DMR_F = M_DMR, DMRdiff_F = M_DMR_meandiff)]; dmrM <- m[sex == "male", .(gene, DMR_M = M_DMR, DMRdiff_M = M_DMR_meandiff)]
x <- merge(merge(x, dmrF, by = "gene", all.x = TRUE), dmrM, by = "gene", all.x = TRUE)
## targeted BH across the 39 (each layer separately)
x[, expr_int_FDR39   := p.adjust(expr_int_P, "BH")]
x[, meth_int_FDR39   := p.adjust(meth_int_P, "BH")]
x[, dmrcpg_int_FDR39 := p.adjust(dmr_int_P, "BH")]
# best layer per gene, Bonferroni-corrected for the 3 per-gene layers (expression, all CpGs, DMR CpGs)
x[, min_int_FDR39 := pmin(1, 3 * pmin(expr_int_FDR39, meth_int_FDR39, dmrcpg_int_FDR39, na.rm = TRUE))]
x[, region_sig_genome := region_int_q_genome < 0.05]
x[, nominal_layers := (expr_int_P < 0.05) + (meth_int_P < 0.05) %in% TRUE + (dmr_int_P < 0.05) %in% TRUE]
x[, verdict := fcase(
  min_int_FDR39 < 0.05 | region_sig_genome %in% TRUE, "SEX-SPECIFIC (interaction FDR<0.05 across the 39)",
  nominal_layers > 0,   "suggestive (nominal interaction p<0.05 only)",
  found_in == "both",   "shared (no sex difference)",
  default =             "one-sex result only, not a tested sex difference")]
setorder(x, min_int_FDR39)
fwrite(x, file.path(B, "SEX_SPECIFICITY_39_cross_omics.csv"))
cat("\n=== Part 1: the 39 cross-omics genes ===\n"); print(x[, .N, by = verdict])
print(x[nominal_layers > 0, .(gene, found_in, MHC, logFC_F = round(logFC_F, 2), logFC_M = round(logFC_M, 2), expr_int_P = signif(expr_int_P, 2),
                              meth_int_P = signif(meth_int_P, 2), dmr_int_P = signif(dmr_int_P, 2), region_q = signif(region_int_q_genome, 2),
                              min_FDR39 = signif(min_int_FDR39, 2), expr_pattern)])

## ---- Part 2: genome-wide sex-specific cross-omics discovery --------------------------------
mg <- meth_gene(di)                                                          # every gene: Bonferroni-within-gene methylation interaction p
setnames(mg, c("gene", "meth_n_cpgs", "meth_int_cpg", "meth_int_pmin", "meth_int_P", "meth_int_dbeta_F", "meth_int_dbeta_M", "meth_int_FDR_genome"))
# 2a expression-first: expression x sex FDR<0.05 genome-wide (either model), then methylation in the SAME genes
e_sig <- ei[interaction_FDR < 0.05 | interaction_FDR_celladj < 0.05]
a <- merge(e_sig[, .(gene, expr_pattern = pattern, logFC_F = female_logFC, FDR_F = female_FDR, logFC_M = male_logFC, FDR_M = male_FDR,
                     expr_int_P = interaction_P, expr_int_FDR = interaction_FDR, expr_int_FDR_celladj = interaction_FDR_celladj)],
           mg, by = "gene", all.x = TRUE)
a <- merge(a, merge(dmrF, dmrM, by = "gene"), by = "gene", all.x = TRUE)
a[, meth_int_FDR_in_set := p.adjust(meth_int_P, "BH")]                       # BH across the expression-interaction genes only
a[, DMR_in_expr_sex := fcase(grepl("FEMALE", expr_pattern), DMR_F, grepl("MALE", expr_pattern), DMR_M, default = DMR_F | DMR_M)]
a[, route := "expression x sex interaction -> methylation"]
# 2b methylation-first: methylation x sex (CpG FDR<0.05 genome-wide or dmrff region q<0.05), then expression interaction
m_genes <- unique(c(di[fdr_bacon < 0.05, gene], ri[q_bh_alltests < 0.05, gene]))
b <- merge(data.table(gene = m_genes), mg, by = "gene")
b <- merge(b, ei[, .(gene, expr_pattern = pattern, logFC_F = female_logFC, FDR_F = female_FDR, logFC_M = male_logFC, FDR_M = male_FDR,
                     expr_int_P = interaction_P, expr_int_FDR = interaction_FDR, expr_int_FDR_celladj = interaction_FDR_celladj)], by = "gene", all.x = TRUE)
b[, expr_int_FDR_in_set := p.adjust(expr_int_P, "BH")]
b[, route := "methylation x sex interaction -> expression"]
disc <- rbindlist(list(a, b), fill = TRUE)
disc[, both_layers_sex_differential := fifelse(route == "expression x sex interaction -> methylation", meth_int_FDR_in_set < 0.05, expr_int_FDR_in_set < 0.05)]
disc[, in_39 := gene %in% g39]
fwrite(disc, file.path(B, "SEX_SPECIFIC_cross_omics_discovery.csv"))
cat("\n=== Part 2a: expression x sex genes (genome FDR<0.05): ", nrow(a), " ===\n", sep = "")
cat("  with a methylation interaction p<0.05 (gene-level):", sum(a$meth_int_P < 0.05, na.rm = TRUE), "| BH<0.05 within set:", sum(a$meth_int_FDR_in_set < 0.05, na.rm = TRUE), "\n")
cat("  with a significant DMR in the sex carrying the expression effect:", sum(a$DMR_in_expr_sex, na.rm = TRUE), "\n")
print(a[order(meth_int_P)][1:15, .(gene, expr_pattern, logFC_F = round(logFC_F, 2), logFC_M = round(logFC_M, 2), expr_int_FDR = signif(expr_int_FDR, 2),
                                   meth_int_P = signif(meth_int_P, 2), meth_FDR_set = signif(meth_int_FDR_in_set, 2), dbF = round(meth_int_dbeta_F, 3), dbM = round(meth_int_dbeta_M, 3), DMR_F, DMR_M)])
cat("\n=== Part 2b: methylation x sex genes: ", nrow(b), " ===\n", sep = "")
print(b[order(expr_int_P)][, .(gene, meth_int_cpg, meth_int_FDR_genome = signif(meth_int_FDR_genome, 2), dbF = round(meth_int_dbeta_F, 3), dbM = round(meth_int_dbeta_M, 3),
                               expr_pattern, expr_int_P = signif(expr_int_P, 2), expr_FDR_set = signif(expr_int_FDR_in_set, 2))])
