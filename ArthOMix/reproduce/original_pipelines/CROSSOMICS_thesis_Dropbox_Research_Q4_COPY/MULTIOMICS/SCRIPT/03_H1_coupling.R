#!/usr/bin/env Rscript
# 03_H1_coupling.R -- H1: do genes nominated by the unpaired discovery analyses show WITHIN-PERSON methylation-expression
# coupling in RA PBMC (GSE138747), more than matched background genes, and in the direction discovery predicts?
# Model (per CpG-gene pair): expression ~ M-value + age + sex + smoking + PBMC cell fractions, fitted by residualising
# both layers on the covariates (Frisch-Waugh) and testing the partial correlation (df = n - p - 2).
#   PC   positive control: genome-wide, promoter CpGs should couple mostly negatively, gene-body CpGs less so
#   T1   enrichment: gene-level coupling (best CpG, Bonferroni within gene; BH across all genes) in set A vs
#        10,000 random gene sets matched on n CpGs, mean expression and expression SD; A vs B vs C (Fisher)
#   T2   direction: set A, mean M of the discovery DMR CpGs vs expression; sign vs the discovery-predicted sign
suppressMessages(library(data.table))
set.seed(20260922)
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
MO  <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q4_cross_Omics_sexstratified_COPY/MULTIOMICS"
TAB <- file.path(MO, "TABLE"); NPERM <- 10000
d   <- readRDS(file.path(MO, "data", "processed", "GSE138747_PBMC_paired.rds"))
ann <- d$ann; X <- d$logcpm; Mv <- log2(d$beta / (1 - d$beta)); ea <- d$epic_ann; rm(d); invisible(gc())
sets <- fread(file.path(TAB, "00_pre_specified_gene_sets.csv")); dcp <- fread(file.path(TAB, "00_discovery_DMR_cpgs.csv"))

## ---- covariates and residualisation ---------------------------------------------------------
cells <- c("B", "NK", "CD8T", "Mono")                                   # CD4T = reference (fractions sum to ~1)
cv <- ann[, c("age", "female", "smoking", cells), with = FALSE]
cv[, smoking := factor(smoking)]
Z <- model.matrix(~ ., data = cv)
resid_rows <- function(Y) {                                            # rows = features; NA handled by mean-imputing then residualising
  Y <- t(Y); if (anyNA(Y)) { mu <- colMeans(Y, na.rm = TRUE); i <- which(is.na(Y), arr.ind = TRUE); Y[i] <- mu[i[, 2]] }
  t(qr.resid(qr(Z), Y))
}
n <- ncol(X); dfree <- n - ncol(Z) - 1
Rx <- resid_rows(X); Rm <- resid_rows(Mv); rm(Mv); invisible(gc())
Rx <- Rx / sqrt(rowSums(Rx^2)); Rm <- Rm / sqrt(rowSums(Rm^2))         # unit-norm rows: r = dot product
pr <- function(r) 2 * pt(-abs(r * sqrt(dfree / (1 - r^2))), dfree)

## ---- CpG -> gene map on EPIC (current HGNC symbols) -------------------------------------------
suppressMessages(library(org.Hs.eg.db))
cur <- keys(org.Hs.eg.db, "SYMBOL")
al  <- as.data.table(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys(org.Hs.eg.db, "ALIAS"), "SYMBOL", "ALIAS")))[, .(k = uniqueN(SYMBOL), s = SYMBOL[1]), by = ALIAS][k == 1]
harm <- function(x) { i <- !(x %in% cur) & x %in% al$ALIAS; x[i] <- al$s[match(x[i], al$ALIAS)]; x }
g2c <- ea[UCSC_RefGene_Name != "", .(gene = strsplit(UCSC_RefGene_Name, ";")[[1]], grp = strsplit(UCSC_RefGene_Group, ";")[[1]]), by = cpg]
g2c[, gene := harm(gene)]
g2c <- g2c[, .(promoter = any(grp %in% c("TSS1500", "TSS200", "5'UTR", "1stExon"))), by = .(gene, cpg)]
g2c <- g2c[gene %in% rownames(Rx) & cpg %in% rownames(Rm)]
say("universe: %d genes expressed in PBMC with >=1 annotated EPIC CpG (%d CpG-gene pairs)", uniqueN(g2c$gene), nrow(g2c))

## ---- all annotated CpG-gene pairs --------------------------------------------------------------
idx <- split(seq_len(nrow(g2c)), ceiling(seq_len(nrow(g2c)) / 1e5)); rr <- numeric(nrow(g2c))
for (ii in idx) rr[ii] <- rowSums(Rx[g2c$gene[ii], , drop = FALSE] * Rm[g2c$cpg[ii], , drop = FALSE])
g2c[, r := rr]; rm(rr)
g2c[, p := pr(r)]
fwrite(g2c, file.path(TAB, "03_all_cpg_gene_coupling.csv.gz"))

## PC: positive control
g2c[, fdr := p.adjust(p, "BH")]
pc <- g2c[fdr < 0.05, .(n_sig = .N, pct_negative = 100 * mean(r < 0)), by = promoter]
bt <- lapply(c(TRUE, FALSE), function(z) binom.test(sum(g2c[fdr < 0.05 & promoter == z, r < 0]), g2c[fdr < 0.05 & promoter == z, .N]))
pc[, p_binom := sapply(promoter, function(z) bt[[if (z) 1 else 2]]$p.value)]
say("positive control (pair FDR<0.05): %s", paste(sprintf("%s: n=%d, %.1f%% negative", fifelse(pc$promoter, "promoter", "body/other"), pc$n_sig, pc$pct_negative), collapse = " | "))

## ---- T1: gene-level coupling + matched enrichment ----------------------------------------------
gl <- g2c[order(p)][, .(n_cpg = .N, best_cpg = cpg[1], best_r = r[1], best_promoter = promoter[1], p_gene = pmin(1, p[1] * .N)), by = gene]
gl[, fdr_gene := p.adjust(p_gene, "BH")][, coupled := fdr_gene < 0.05]
gl[, `:=`(mean_expr = rowMeans(X[gene, ]), sd_expr = apply(X[gene, ], 1, sd))]
gl <- merge(gl, dcast(sets[, .(gene, set, v = TRUE)], gene ~ set, value.var = "v", fill = FALSE), by = "gene", all.x = TRUE)
for (s in c("A", "A_core", "B", "C")) set(gl, which(is.na(gl[[s]])), s, FALSE)
fwrite(gl, file.path(TAB, "03_gene_level_coupling.csv"))
say("gene-level: %d of %d genes coupled (FDR<0.05, %.1f%%)", sum(gl$coupled), nrow(gl), 100 * mean(gl$coupled))
## matching strata: tertiles of n_cpg, mean expression, SD
q3 <- function(x) cut(x, unique(quantile(x, 0:3 / 3)), include.lowest = TRUE, labels = FALSE)
gl[, stratum := paste(q3(log(n_cpg)), q3(mean_expr), q3(sd_expr))]
bg_pool <- split(gl[A == FALSE & B == FALSE & C == FALSE, which = FALSE]$gene, gl[A == FALSE & B == FALSE & C == FALSE, stratum])
coupled_of <- setNames(gl$coupled, gl$gene)
bgd <- gl[A == FALSE & B == FALSE & C == FALSE]
pool_for <- function(st) { p <- bg_pool[[st]]                              # empty stratum -> fall back to the n-CpG tertile alone
  if (length(p) >= 5) p else bgd[startsWith(stratum, paste0(substr(st, 1, 1), " ")), gene] }
pools <- setNames(lapply(unique(gl$stratum), pool_for), unique(gl$stratum))
perm_test <- function(sname) {
  g <- gl[get(sname) == TRUE]; obs <- mean(g$coupled); need <- g[, .N, by = stratum]
  null <- replicate(NPERM, mean(coupled_of[unlist(lapply(seq_len(nrow(need)), function(i) { p <- pools[[need$stratum[i]]]
    p[sample.int(length(p), need$N[i], replace = length(p) < need$N[i])] }))]))
  data.table(set = sname, n_genes_tested = nrow(g), n_coupled = sum(g$coupled), pct_coupled = 100 * obs, null_mean_pct = 100 * mean(null),
             fold = obs / mean(null), p_perm = (1 + sum(null >= obs)) / (NPERM + 1))
}
t1 <- rbindlist(lapply(c("A", "A_core", "B", "C"), perm_test))
fis <- function(a, b) { x <- gl[get(a) == TRUE | get(b) == TRUE]; x <- x[!(get(a) & get(b))]
  f <- fisher.test(table(factor(x[[a]], c(TRUE, FALSE)), factor(x$coupled, c(TRUE, FALSE)))); data.table(comparison = paste(a, "vs", b), OR = f$estimate, p = f$p.value) }
t1c <- rbindlist(list(fis("A", "B"), fis("A", "C")))
fwrite(t1, file.path(TAB, "03_T1_enrichment_vs_matched.csv")); fwrite(t1c, file.path(TAB, "03_T1_set_comparisons.csv"))
cat("\n=== T1 coupling enrichment (vs matched random genes) ===\n"); print(t1[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)])
print(t1c[, .(comparison, OR = signif(OR, 3), p = signif(p, 3))])

## ---- T2: direction at the discovery DMR CpGs (set A) --------------------------------------------
A <- sets[set == "A"]
dc <- dcp[gene %in% A$gene & cpg %in% rownames(Rm) & gene %in% rownames(Rx)]
cov_tab <- dcp[gene %in% A$gene, .(n_disc = .N, n_on_epic = sum(cpg %in% rownames(Rm))), by = gene]
t2 <- dc[, {
  sc <- colMeans(Rm[cpg, , drop = FALSE])                                          # region score: mean of standardised residual M
  sc <- sc / sqrt(sum(sc^2)); r <- sum(Rx[gene[1], ] * sc)
  .(n_cpg = .N, pct_promoter = 100 * mean(promoter %in% TRUE), r = r, p = pr(r)) }, by = gene]
t2 <- merge(t2, A[, .(gene, expected_sign, expr_dir, dmr_dir, MHC)], by = "gene")
t2[, `:=`(sign_match = sign(r) == expected_sign, signed_r = r * expected_sign)]
t2[, fdr := p.adjust(p, "BH")]
t2[, loc := fifelse(pct_promoter >= 50, "promoter", "gene body")]
fwrite(merge(t2, cov_tab, by = "gene", all.x = TRUE), file.path(TAB, "03_T2_direction_setA.csv"))
dir_test <- function(x, lab) { b <- binom.test(sum(x$sign_match), nrow(x)); w <- wilcox.test(x$signed_r, mu = 0, alternative = "greater")
  data.table(subset = lab, n = nrow(x), sign_match = sum(x$sign_match), pct = 100 * mean(x$sign_match), p_binom = b$p.value,
             median_signed_r = median(x$signed_r), p_wilcox_greater = w$p.value, n_nominal = sum(x$p < 0.05), n_fdr05 = sum(x$fdr < 0.05)) }
t2s <- rbindlist(list(dir_test(t2, "all set A"), dir_test(t2[p < 0.05], "set A, nominal p<0.05"),
                      dir_test(t2[loc == "promoter"], "promoter DMRs"), dir_test(t2[loc == "gene body"], "gene-body DMRs"),
                      dir_test(t2[expected_sign < 0], "expected opposite (hyper/down, hypo/up)"), dir_test(t2[expected_sign > 0], "expected same (hyper/up, hypo/down)")))
fwrite(t2s, file.path(TAB, "03_T2_direction_summary.csv"))
cat("\n=== T2 direction at discovery DMR CpGs (set A) ===\n"); print(t2s[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)])
cat("EPIC coverage of discovery CpGs:", sum(cov_tab$n_on_epic), "/", sum(cov_tab$n_disc), "| genes tested:", nrow(t2), "/", nrow(A), "\n")
print(t2[fdr < 0.05 | p < 0.01][order(p), .(gene, n_cpg, loc, r = round(r, 2), p = signif(p, 2), fdr = signif(fdr, 2), expected = expected_sign, sign_match, MHC)])
say("DONE")
