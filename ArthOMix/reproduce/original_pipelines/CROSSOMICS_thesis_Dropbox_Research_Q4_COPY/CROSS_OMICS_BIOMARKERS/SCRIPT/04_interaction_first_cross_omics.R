#!/usr/bin/env Rscript
# 04_interaction_first_cross_omics.R -- sex-specific cross-omics, starting from the interaction layer.
# Anchor: genes with a significant expression x sex interaction (limma, genome-wide FDR<0.05, either the
# unadjusted or the cell-composition-adjusted model). For each, methylation is asked to SUPPORT the sex
# difference in the sex that carries the expression effect ("effect sex"):
#   M1  significant DMR (DMRcate FDR<0.05) in the effect sex; sex-restricted if absent in the other sex
#   M2  best CpG in the effect sex (bacon p, Bonferroni within gene), BH across the anchor genes
#   M3  methylation x sex interaction (best CpG, Bonferroni within gene), BH across the anchor genes
#   M4  the methylation change is larger in the effect sex (|dbeta effect sex| > |dbeta other sex|) at the best CpG
# Enrichment: are anchor genes more likely than other genes to carry a DMR restricted to the male stratum?
suppressMessages({ library(data.table); library(org.Hs.eg.db) })
fread <- function(f, ...) data.table::fread(text = readLines(f, warn = FALSE), ...)   # Dropbox-safe read
TH  <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/Thesis_chapters"
Q4  <- file.path(TH, "Research_Q4_cross_Omics_sexstratified_COPY")
B   <- file.path(Q4, "CROSS_OMICS_BIOMARKERS", "TABLE")
TR  <- file.path(TH, "Research_Q2_TRANSCRIPTOMICS_sexstratified_COPY")
ME  <- file.path(TH, "Research_Q3_METHYLOMICS_sexstratified_COPY")

cur <- keys(org.Hs.eg.db, "SYMBOL")
al  <- as.data.table(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys(org.Hs.eg.db, "ALIAS"), "SYMBOL", "ALIAS")))[, .(n = uniqueN(SYMBOL), s = SYMBOL[1]), by = ALIAS][n == 1]
harm <- function(x) { x <- trimws(x); i <- !(x %in% cur) & x %in% al$ALIAS; x[i] <- al$s[match(x[i], al$ALIAS)]; x }
c2g <- readRDS(file.path(B, "cpg_gene_map.rds"))
m   <- fread(file.path(B, "MASTER_cross_omics_gene_by_sex.csv"))

## ---- anchor: expression x sex genes --------------------------------------------------------
ei <- fread(file.path(TR, "11_SEX_INTERACTION_TESTING", "TABLE", "DEG_interaction_full.csv"))[, gene := harm(gene)][order(interaction_P)][, .SD[1], by = gene]
a  <- ei[interaction_FDR < 0.05 | interaction_FDR_celladj < 0.05]
a[, effect_sex := fcase(pattern == "MALE-restricted", "male", pattern == "FEMALE-restricted", "female",
                        pattern == "OPPOSITE direction", "both",
                        default = fifelse(abs(male_logFC) >= abs(female_logFC), "male", "female"))]
a[, int_robust_celladj := interaction_FDR_celladj < 0.05]
cat(sprintf("anchor genes: %d (pattern: %s)\n", nrow(a), paste(names(table(a$pattern)), table(a$pattern), sep = "=", collapse = ", ")))

## ---- methylation layers --------------------------------------------------------------------
dmp <- lapply(c(female = "female", male = "male"), function(sx)
  merge(fread(file.path(ME, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", sprintf("dmp_%s_full.csv", sx)), select = c("cpg", "dbeta", "p_bacon", "fdr_bacon")),
        c2g[, .(cpg, gene, region, promoter)], by = "cpg"))
di  <- merge(fread(file.path(ME, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "dmp_interaction_sva_full.csv"), select = c("cpg", "dbeta_female", "dbeta_male", "p_bacon")),
             c2g[, .(cpg, gene)], by = "cpg")
best <- function(d, tag) { r <- d[order(p_bacon)][, .(cpg = cpg[1], n = .N, p = pmin(1, p_bacon[1] * .N), db = dbeta[1], reg = region[1]), by = gene]
  setnames(r, -1, paste0(tag, c("_cpg", "_ncpg", "_Pgene", "_dbeta", "_region"))); r }
bF <- best(dmp$female, "dmpF"); bM <- best(dmp$male, "dmpM")
bI <- di[order(p_bacon)][, .(int_cpg = cpg[1], int_Pgene = pmin(1, p_bacon[1] * .N), int_dbF = dbeta_female[1], int_dbM = dbeta_male[1]), by = gene]
dmr <- merge(m[sex == "female", .(gene, DMR_F = M_DMR, DMR_F_best = M_DMR_best, DMR_F_diff = M_DMR_meandiff, DMR_F_FDR = M_DMR_FDR, measured = M_measured, E_measured)],
             m[sex == "male",   .(gene, DMR_M = M_DMR, DMR_M_best = M_DMR_best, DMR_M_diff = M_DMR_meandiff, DMR_M_FDR = M_DMR_FDR)], by = "gene", all = TRUE)
net <- merge(m[sex == "female", .(gene, poolF = M_NET, hubF = M_n_pool_hub)], m[sex == "male", .(gene, poolM = M_NET, hubM = M_n_pool_hub)], by = "gene", all = TRUE)
mr  <- m[, .(E_MR_tested = any(E_MR_tested), E_MR = any(E_MR), M_MR = any(M_MR | M_MRext_credible)), by = gene]

x <- Reduce(function(p, q) merge(p, q, by = "gene", all.x = TRUE),
            list(a[, .(gene, pattern, effect_sex, logFC_F = female_logFC, FDR_F = female_FDR, logFC_M = male_logFC, FDR_M = male_FDR,
                       int_logFC = interaction_logFC, int_P = interaction_P, int_FDR = interaction_FDR, int_FDR_celladj = interaction_FDR_celladj, int_robust_celladj)],
                 dmr, bF, bM, bI, net, mr))
for (v in c("DMR_F", "DMR_M", "poolF", "poolM")) set(x, which(is.na(x[[v]])), v, FALSE)

## M1 DMR in effect sex, sex-restricted DMR
x[, M1_DMR_effect_sex := fcase(effect_sex == "male", DMR_M, effect_sex == "female", DMR_F, default = DMR_F | DMR_M)]
x[, M1_DMR_sex_restricted := fcase(effect_sex == "male", DMR_M & !DMR_F, effect_sex == "female", DMR_F & !DMR_M, default = xor(DMR_F, DMR_M))]
## M2 best CpG in the effect sex (both -> the smaller of the two), BH across anchor genes
x[, M2_P := fcase(effect_sex == "male", dmpM_Pgene, effect_sex == "female", dmpF_Pgene, default = pmin(1, 2 * pmin(dmpF_Pgene, dmpM_Pgene)))]
x[, M2_FDR := p.adjust(M2_P, "BH")]
## M3 methylation x sex interaction
x[, M3_FDR := p.adjust(int_Pgene, "BH")]
## M4 methylation change larger in the effect sex at the interaction CpG
x[, M4_larger_in_effect_sex := fcase(effect_sex == "male", abs(int_dbM) > abs(int_dbF), effect_sex == "female", abs(int_dbF) > abs(int_dbM),
                                     default = sign(int_dbF) != sign(int_dbM))]
## evidence grade
x[, meth_support_n := M1_DMR_effect_sex + (M2_FDR < 0.05) %in% TRUE + (M3_FDR < 0.05) %in% TRUE]
x[, grade := fcase(
  (M3_FDR < 0.05) %in% TRUE & (M1_DMR_effect_sex | (M2_FDR < 0.05) %in% TRUE),       "A: sex-differential in both layers",
  (M1_DMR_sex_restricted | (M2_FDR < 0.05) %in% TRUE) & M4_larger_in_effect_sex %in% TRUE, "B: expression x sex + sex-restricted methylation change",
  M1_DMR_effect_sex | (M2_FDR < 0.05) %in% TRUE,                                       "C: expression x sex + methylation change in effect sex",
  default =                                                                            "D: expression x sex only")]
setorder(x, grade, int_FDR)
fwrite(x, file.path(B, "SEXINT_first_cross_omics_53.csv"))

cat("\n=== grades ===\n"); print(x[, .N, by = grade])
cat("\nmethylation support counts: DMR in effect sex", sum(x$M1_DMR_effect_sex), "| sex-restricted DMR", sum(x$M1_DMR_sex_restricted),
    "| effect-sex CpG FDR<0.05", sum(x$M2_FDR < 0.05, na.rm = TRUE), "| meth x sex FDR<0.05", sum(x$M3_FDR < 0.05, na.rm = TRUE),
    "| meth x sex nominal p<0.05", sum(x$int_Pgene < 0.05, na.rm = TRUE), "| no methylation data", sum(is.na(x$dmpM_Pgene)), "\n")
print(x[!startsWith(grade, "D"), .(grade = substr(grade, 1, 1), gene, pattern, logFC_F = round(logFC_F, 2), logFC_M = round(logFC_M, 2), int_FDR = signif(int_FDR, 2),
         celladj = int_robust_celladj, DMR_F, DMR_M, M2_FDR = signif(M2_FDR, 2), dmp_dbeta = round(fifelse(effect_sex == "female", dmpF_dbeta, dmpM_dbeta), 3),
         meth_int_P = signif(int_Pgene, 2), larger_in_eff = M4_larger_in_effect_sex, E_MR, M_MR)])

## ---- enrichment: do anchor genes carry sex-restricted (male-only) DMRs more than other genes? ----
u <- dmr[measured == TRUE & E_measured == TRUE]
u[, anchor := gene %in% x$gene]
u[, anchor_male := gene %in% x[effect_sex == "male", gene]]
enr <- rbindlist(lapply(list(
  list("anchor genes x any DMR (either sex)", u$anchor, u$DMR_F | u$DMR_M),
  list("male-effect anchor genes x male DMR", u$anchor_male, u$DMR_M),
  list("male-effect anchor genes x male-only DMR", u$anchor_male, u$DMR_M & !u$DMR_F)), function(t) {
  tb <- table(factor(t[[2]], c(TRUE, FALSE)), factor(t[[3]], c(TRUE, FALSE))); f <- fisher.test(tb)
  data.table(test = t[[1]], n = sum(tb), a = tb[1, 1], b = tb[1, 2], c = tb[2, 1], d = tb[2, 2], OR = f$estimate, lo = f$conf.int[1], hi = f$conf.int[2], p = f$p.value) }))
fwrite(enr, file.path(B, "SEXINT_first_enrichment.csv"))
cat("\n=== enrichment (universe: genes measured on both platforms) ===\n"); print(enr[, .(test, n, a, b, OR = round(OR, 2), ci = sprintf("%.2f-%.2f", lo, hi), p = signif(p, 3))])
