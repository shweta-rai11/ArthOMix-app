#!/usr/bin/env Rscript
# 04_H2_integration.R -- H2: in the same RA patients (GSE138747 PBMC, n=79), does combining expression AND methylation of
# the discovery gene sets explain a clinical outcome better than either layer alone?
#   outcomes  responder (EULAR good/moderate vs none, 6 months anti-TNF; primary), anti-CCP+, RF+ (secondary)
#   models    clinical (age, sex, drug, PBMC cell fractions) | + expression | + methylation | + both
#   fit       elastic net (alpha 0.5); clinical terms unpenalised; lambda by inner 5-fold CV;
#             outer stratified 5-fold CV repeated R times -> pooled out-of-fold AUC per repeat
#   compare   paired dAUC across repeats, Nadeau-Bengio corrected resampled t-test
#   nulls     (i) random gene sets of the same size, combined model; (ii) label permutation
# Gene sets are fixed from the discovery analyses (TABLE/04_gene_sets_H2.csv), not from these data.
suppressMessages({ library(data.table); library(glmnet); library(parallel) })
set.seed(20260922)
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
Q4  <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q4_cross_Omics_sexstratified_COPY"
MO  <- file.path(Q4, "MULTIOMICS"); TAB <- file.path(MO, "TABLE"); THS <- dirname(Q4)
R_MAIN <- 20; N_NULL <- 100; R_NULL <- 5; N_PERM <- 100; CORES <- max(1, detectCores() - 2)
fread <- function(f, ...) data.table::fread(text = readLines(f, warn = FALSE), ...)

d <- readRDS(file.path(MO, "data", "processed", "GSE138747_PBMC_paired.rds"))
ann <- d$ann; X <- d$logcpm; B <- d$beta; ea <- d$epic_ann; rm(d); invisible(gc())
Mv <- log2(B / (1 - B)); rm(B); invisible(gc())
if (anyNA(Mv)) { i <- which(is.na(Mv), arr.ind = TRUE); Mv[i] <- rowMeans(Mv, na.rm = TRUE)[i[, 1]] }

## ---- gene sets (all defined in the discovery chapters) ---------------------------------------------
s00  <- fread(file.path(TAB, "00_pre_specified_gene_sets.csv")); dcp <- fread(file.path(TAB, "00_discovery_DMR_cpgs.csv"))
mr39 <- fread(file.path(Q4, "CROSS_OMICS_39_BIOMARKERS.csv"))$gene
sx53 <- fread(file.path(Q4, "CROSS_OMICS_BIOMARKERS", "TABLE", "SEXINT_first_cross_omics_53.csv"))
sexint6 <- sx53[int_robust_celladj == TRUE & gene != "KDM5D", gene]                    # KDM5D: Y-linked
# transcriptomics MR -> feature-selection consensus panel (Q2 06_FEATURE_SELECTION/TABLE/mr_fs_summary.csv, consensus_genes)
tx_panel <- c("C6orf136", "ESYT1", "GNL1", "IKZF3", "MED1", "SMARCC2", "HLA-DMA", "INPP5B", "VPS52")
mp <- rbindlist(lapply(c("FEMALE", "MALE"), function(s) fread(file.path(THS, "Research_Q3_METHYLOMICS_sexstratified_COPY", "10_DIAGNOSTIC_CLASSIFICATION", "TABLE", sprintf("Figure1_%s_panel_cpgs.csv", s)))[, .(cpg, gene)]))
meth_panel_cpgs <- unique(mp$cpg)
sets <- list(A = s00[set == "A", gene], A_core = s00[set == "A_core", gene], MR39 = mr39, TX_PANEL = tx_panel,
             METH_PANEL = unique(mp[gene != "", gene]), SEXINT6 = sexint6)
fwrite(rbindlist(lapply(names(sets), function(s) data.table(set = s, gene = sets[[s]]))), file.path(TAB, "04_gene_sets_H2.csv"))

## ---- methylation feature per gene: mean M of its discovery DMR CpGs; else promoter CpGs; else all annotated CpGs ----
g2c <- ea[UCSC_RefGene_Name != "", .(gene = strsplit(UCSC_RefGene_Name, ";")[[1]], grp = strsplit(UCSC_RefGene_Group, ";")[[1]]), by = cpg]
g2c <- g2c[cpg %in% rownames(Mv), .(promoter = any(grp %in% c("TSS1500", "TSS200", "5'UTR", "1stExon"))), by = .(gene, cpg)]
meth_cpgs <- function(g) { c1 <- intersect(dcp[gene == g, cpg], rownames(Mv)); if (length(c1)) return(list(c1, "discovery DMR"))
  c2 <- g2c[gene == g & promoter == TRUE, cpg]; if (length(c2)) return(list(c2, "promoter")); c3 <- g2c[gene == g, cpg]
  if (length(c3)) list(c3, "gene body") else list(character(), "none") }
gene_meth <- function(genes) { out <- lapply(genes, function(g) { m <- meth_cpgs(g); if (!length(m[[1]])) return(NULL)
  v <- colMeans(Mv[m[[1]], , drop = FALSE]); list(v = v, src = m[[2]], n = length(m[[1]])) })
  names(out) <- genes; out <- out[!sapply(out, is.null)]
  list(M = if (length(out)) do.call(rbind, lapply(out, `[[`, "v")) else NULL, src = data.table(gene = names(out), src = sapply(out, `[[`, "src"), n_cpg = sapply(out, `[[`, "n"))) }
feat <- function(sname, genes) {
  ge <- intersect(genes, rownames(X)); E <- X[ge, , drop = FALSE]; rownames(E) <- paste0("E_", ge)
  if (sname == "METH_PANEL") { cp <- intersect(meth_panel_cpgs, rownames(Mv)); M <- Mv[cp, , drop = FALSE]; src <- data.table(gene = cp, src = "panel CpG", n_cpg = 1) }
  else { gm <- gene_meth(genes); M <- gm$M; src <- gm$src }
  if (!is.null(M)) rownames(M) <- paste0("M_", rownames(M))
  list(E = t(E), M = if (is.null(M)) NULL else t(M), src = src)
}

## ---- clinical block -----------------------------------------------------------------------------
C <- model.matrix(~ age + female + drug + B + NK + CD8T + Mono, data = ann)[, -1]
outcomes <- list(responder = ann$responder, ccp_pos = ann$ccp_pos, rf_pos = ann$rf_pos)

auc <- function(y, p) { r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
strat_folds <- function(y, k = 5) { f <- integer(length(y)); for (cl in unique(y)) { i <- which(y == cl); f[i] <- sample(rep_len(1:k, length(i))) }; f }
cv_auc <- function(Xm, y, pen, folds) {
  p <- numeric(length(y))
  for (k in sort(unique(folds))) { tr <- folds != k
    mu <- colMeans(Xm[tr, , drop = FALSE]); sdv <- apply(Xm[tr, , drop = FALSE], 2, sd); sdv[sdv == 0] <- 1
    Xs <- sweep(sweep(Xm, 2, mu), 2, sdv, "/")
    fit <- tryCatch(cv.glmnet(Xs[tr, , drop = FALSE], y[tr], family = "binomial", alpha = 0.5, nfolds = 5, penalty.factor = pen,
                              foldid = strat_folds(y[tr])), error = function(e) NULL)
    p[!tr] <- if (is.null(fit)) mean(y[tr]) else as.numeric(predict(fit, Xs[!tr, , drop = FALSE], s = "lambda.min", type = "response")) }
  auc(y, p)
}
run_models <- function(F, y, R, which = c("clinical", "expr", "meth", "both")) {
  blocks <- list(clinical = C, expr = cbind(C, F$E), meth = if (is.null(F$M)) NULL else cbind(C, F$M), both = if (is.null(F$M)) NULL else cbind(C, F$E, F$M))
  folds <- replicate(R, strat_folds(y), simplify = FALSE)
  rbindlist(lapply(which, function(mn) { Xm <- blocks[[mn]]; if (is.null(Xm)) return(NULL)
    pen <- c(rep(0, ncol(C)), rep(1, ncol(Xm) - ncol(C)))
    if (mn == "clinical") pen <- rep(1, ncol(C))            # clinical-only: all penalised (glmnet needs >=1 penalised term)
    data.table(model = mn, rep = seq_len(R), auc = sapply(folds, function(f) cv_auc(Xm, y, pen, f)), n_feat = ncol(Xm) - ncol(C)) }))
}
nb_test <- function(a, b, ratio = 1 / 4) { dd <- a - b; R <- length(dd); v <- var(dd) * (1 / R + ratio)
  tt <- mean(dd) / sqrt(v); c(dAUC = mean(dd), lo = mean(dd) - qt(0.975, R - 1) * sqrt(v), hi = mean(dd) + qt(0.975, R - 1) * sqrt(v), p = 2 * pt(-abs(tt), R - 1)) }

## ---- main runs --------------------------------------------------------------------------------
say("n = %d; responders %d / %d; anti-CCP+ %d; RF+ %d; cores %d", nrow(ann), sum(ann$responder), nrow(ann), sum(ann$ccp_pos), sum(ann$rf_pos), CORES)
jobs <- CJ(set = names(sets), outcome = names(outcomes), sorted = FALSE)
FE <- lapply(setNames(names(sets), names(sets)), function(s) feat(s, sets[[s]]))
fwrite(rbindlist(lapply(names(FE), function(s) data.table(set = s, n_genes = length(sets[[s]]), n_expr_feat = ncol(FE[[s]]$E),
       n_meth_feat = if (is.null(FE[[s]]$M)) 0L else ncol(FE[[s]]$M), meth_source = paste(names(table(FE[[s]]$src$src)), table(FE[[s]]$src$src), sep = "=", collapse = "; ")))),
       file.path(TAB, "04_H2_feature_counts.csv"))
res <- rbindlist(mclapply(seq_len(nrow(jobs)), function(i) { set.seed(1000 + i)
  r <- run_models(FE[[jobs$set[i]]], outcomes[[jobs$outcome[i]]], R_MAIN); r[, `:=`(set = jobs$set[i], outcome = jobs$outcome[i])] }, mc.cores = CORES))
fwrite(res, file.path(TAB, "04_H2_auc_by_repeat.csv"))
summ <- res[, .(auc_mean = mean(auc), auc_lo = quantile(auc, 0.025), auc_hi = quantile(auc, 0.975), n_feat = n_feat[1]), by = .(outcome, set, model)]
cmp <- res[, { w <- dcast(.SD, rep ~ model, value.var = "auc"); o <- list()
  if ("both" %in% names(w)) { o$both_vs_expr <- nb_test(w$both, w$expr); o$both_vs_meth <- nb_test(w$both, w$meth) }
  o$expr_vs_clin <- nb_test(w$expr, w$clinical); if ("meth" %in% names(w)) o$meth_vs_clin <- nb_test(w$meth, w$clinical)
  rbindlist(lapply(names(o), function(k) as.data.table(as.list(o[[k]]))[, comparison := k])) }, by = .(outcome, set)]
fwrite(summ, file.path(TAB, "04_H2_auc_summary.csv")); fwrite(cmp, file.path(TAB, "04_H2_model_comparisons.csv"))
say("main runs done")

## ---- nulls for the primary outcome: random gene sets (combined model) and label permutation ----------
y <- outcomes$responder
univ <- intersect(rownames(X), unique(g2c$gene))
nullset <- rbindlist(lapply(c("A", "MR39", "TX_PANEL"), function(s) { k <- ncol(FE[[s]]$E)
  v <- unlist(mclapply(seq_len(N_NULL), function(j) { set.seed(5000 + j); g <- sample(univ, k); F <- feat("random", g)
    r <- run_models(F, y, R_NULL, which = "both"); mean(r$auc) }, mc.cores = CORES))
  obs <- summ[outcome == "responder" & set == s & model == "both", auc_mean]
  data.table(set = s, n_genes = k, observed_auc_both = obs, null_mean = mean(v), null_95 = quantile(v, 0.95), p_emp = (1 + sum(v >= obs)) / (N_NULL + 1)) }))
perm <- unlist(mclapply(seq_len(N_PERM), function(j) { set.seed(9000 + j); yp <- sample(y)
  mean(run_models(FE$A, yp, 2, which = "both")$auc) }, mc.cores = CORES))
nullset <- rbind(nullset, data.table(set = "label permutation (set A, both)", n_genes = ncol(FE$A$E), observed_auc_both = summ[outcome == "responder" & set == "A" & model == "both", auc_mean],
                                     null_mean = mean(perm), null_95 = quantile(perm, 0.95), p_emp = (1 + sum(perm >= summ[outcome == "responder" & set == "A" & model == "both", auc_mean])) / (N_PERM + 1)))
fwrite(nullset, file.path(TAB, "04_H2_null_comparisons.csv"))

cat("\n=== AUC (mean over", R_MAIN, "repeats of nested 5-fold CV) ===\n")
print(dcast(summ, outcome + set ~ model, value.var = "auc_mean")[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
cat("\n=== combined vs single layer (Nadeau-Bengio corrected) ===\n")
print(cmp[, .(outcome, set, comparison, dAUC = round(dAUC, 3), ci = sprintf("%.3f to %.3f", lo, hi), p = signif(p, 2))])
cat("\n=== nulls (responder) ===\n"); print(nullset[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
say("DONE")
