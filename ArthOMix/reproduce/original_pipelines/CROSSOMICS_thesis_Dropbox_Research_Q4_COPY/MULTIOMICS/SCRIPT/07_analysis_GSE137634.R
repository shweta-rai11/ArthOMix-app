#!/usr/bin/env Rscript
# 07_analysis_GSE137634.R -- paired CD4+ T and B cells, treatment-naive early arthritis: RA vs disease controls.
# Per cell type, with the gene sets fixed in 00 / 04 (discovery: whole blood, unpaired, RA vs healthy controls):
#   R   replication: RA vs DC direction of expression (sets A, B) and of discovery-DMR methylation (sets A, C) vs discovery
#   H1  within-person methylation-expression coupling (expr ~ M + age + sex + RA), set A vs matched random genes; direction
#   H2  RA vs DC classification: clinical (age, sex; unpenalised logistic) | + expression | + methylation | + both;
#       elastic net, nested 5-fold CV x 20; pre-specified sets + DATA_DRIVEN (top 50 genes / 50 CpGs chosen inside each
#       training fold, genome-wide); nulls: random gene sets, label permutation
suppressMessages({ library(data.table); library(limma); library(glmnet); library(parallel) })
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
fread <- function(f, ...) data.table::fread(text = readLines(f, warn = FALSE), ...)
Q4  <- "/Users/swetarai/Library/CloudStorage/Dropbox/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q4_cross_Omics_sexstratified_COPY"
MO  <- file.path(Q4, "MULTIOMICS"); TAB <- file.path(MO, "TABLE"); CORES <- max(1, detectCores() - 2)
R_MAIN <- 20; N_NULL <- 100; R_NULL <- 5; N_PERM <- 100; NPERM_H1 <- 10000; K_DD <- 50
s00 <- fread(file.path(TAB, "00_pre_specified_gene_sets.csv")); dcp <- fread(file.path(TAB, "00_discovery_DMR_cpgs.csv"))
s04 <- fread(file.path(TAB, "04_gene_sets_H2.csv"))
mp  <- rbindlist(lapply(c("FEMALE", "MALE"), function(s) fread(file.path(dirname(Q4), "Research_Q3_METHYLOMICS_sexstratified_COPY", "10_DIAGNOSTIC_CLASSIFICATION", "TABLE", sprintf("Figure1_%s_panel_cpgs.csv", s)))[, .(cpg, gene)]))
PROM <- c("TSS1500", "TSS200", "5'UTR", "1stExon")

auc <- function(y, p) { r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
strat_folds <- function(y, k = 5) { f <- integer(length(y)); for (cl in unique(y)) { i <- which(y == cl); f[i] <- sample(rep_len(1:k, length(i))) }; f }
nb_test <- function(a, b, ratio = 1 / 4) { dd <- a - b; R <- length(dd); v <- var(dd) * (1 / R + ratio); tt <- mean(dd) / sqrt(v)
  c(dAUC = mean(dd), lo = mean(dd) - qt(0.975, R - 1) * sqrt(v), hi = mean(dd) + qt(0.975, R - 1) * sqrt(v), p = 2 * pt(-abs(tt), R - 1)) }
rv <- function(a) { m <- rowMeans(a); rowSums((a - m)^2) / (ncol(a) - 1) }
rowt <- function(M, y) { a <- M[, y == 1, drop = FALSE]; b <- M[, y == 0, drop = FALSE]
  (rowMeans(a) - rowMeans(b)) / sqrt(rv(a) / ncol(a) + rv(b) / ncol(b)) }

run_cell <- function(cell) {
  set.seed(20260922)
  d <- readRDS(file.path(MO, "data", "processed", sprintf("GSE137634_%s_paired.rds", cell)))
  ann <- d$ann; X <- d$expr; Mv <- log2(d$beta / (1 - d$beta)); a4 <- d$ann450; rm(d); invisible(gc())
  if (anyNA(Mv)) { i <- which(is.na(Mv), arr.ind = TRUE); Mv[i] <- rowMeans(Mv, na.rm = TRUE)[i[, 1]] }
  y <- ann$RA; n <- length(y)
  g2c <- a4[UCSC_RefGene_Name != "", .(gene = strsplit(UCSC_RefGene_Name, ";")[[1]], grp = strsplit(UCSC_RefGene_Group, ";")[[1]]), by = cpg]
  g2c <- g2c[cpg %in% rownames(Mv), .(promoter = any(grp %in% PROM)), by = .(gene, cpg)]
  say("%s: n=%d (RA %d), genes %d, CpGs %d", cell, n, sum(y), nrow(X), nrow(Mv))

  ## ---------------- R: replication of discovery direction (RA vs DC) ----------------
  des <- model.matrix(~ RA + age + female, data = ann)
  fe <- eBayes(lmFit(X, des)); te <- data.table(gene = rownames(X), logFC = fe$coefficients[, "RA"], p = fe$p.value[, "RA"])
  genesAC <- unique(s00[set %in% c("A", "C"), gene])
  rs <- rbindlist(lapply(genesAC, function(g) { cc <- intersect(dcp[gene == g, cpg], rownames(Mv)); if (!length(cc)) return(NULL)
    data.table(gene = g, n_cpg = length(cc), score = list(colMeans(Mv[cc, , drop = FALSE]))) }))
  RS <- do.call(rbind, rs$score); rownames(RS) <- rs$gene
  fm <- eBayes(lmFit(RS, des)); tm <- data.table(gene = rownames(RS), dM = fm$coefficients[, "RA"], pM = fm$p.value[, "RA"], n_cpg = rs$n_cpg)
  rep_test <- function(sname, layer) { s <- s00[set == sname]
    x <- if (layer == "expression") merge(s[, .(gene, dir = expr_dir)], te, by = "gene") else merge(s[, .(gene, dir = dmr_dir)], tm[, .(gene, logFC = dM, p = pM)], by = "gene")
    x <- x[!is.na(dir)]; x[, same := sign(logFC) == dir]; b <- binom.test(sum(x$same), nrow(x)); xn <- x[p < 0.05]
    bn <- if (nrow(xn)) binom.test(sum(xn$same), nrow(xn))$p.value else NA_real_
    data.table(cell, set = sname, layer, n = nrow(x), same_dir = sum(x$same), pct = 100 * mean(x$same), p_binom = b$p.value,
               n_nominal = nrow(xn), same_dir_nominal = sum(xn$same), p_binom_nominal = bn, n_fdr05_in_set = sum(p.adjust(x$p, "BH") < 0.05)) }
  R <- rbindlist(list(rep_test("A", "expression"), rep_test("A_core", "expression"), rep_test("B", "expression"),
                      rep_test("A", "methylation"), rep_test("A_core", "methylation"), rep_test("C", "methylation")))
  fwrite(merge(merge(s00[set == "A", .(gene, expr_dir, dmr_dir, MHC)], te, by = "gene", all.x = TRUE), tm, by = "gene", all.x = TRUE),
         file.path(TAB, sprintf("07_R_setA_genes_%s.csv", cell)))

  ## ---------------- H1: within-person coupling ----------------
  Z <- model.matrix(~ age + female + RA, data = ann); dfree <- n - ncol(Z) - 1
  res_rows <- function(Y) { r <- t(qr.resid(qr(Z), t(Y))); r / sqrt(rowSums(r^2)) }
  Rx <- res_rows(X); Rm <- res_rows(Mv)
  pr <- function(r) 2 * pt(-abs(r * sqrt(dfree / (1 - r^2))), dfree)
  gp <- g2c[gene %in% rownames(Rx)]
  idx <- split(seq_len(nrow(gp)), ceiling(seq_len(nrow(gp)) / 1e5)); rr <- numeric(nrow(gp))
  for (ii in idx) rr[ii] <- rowSums(Rx[gp$gene[ii], , drop = FALSE] * Rm[gp$cpg[ii], , drop = FALSE])
  gp[, `:=`(r = rr, p = pr(rr))]; gp[, fdr := p.adjust(p, "BH")]
  pc <- gp[fdr < 0.05, .(n_pairs = .N, pct_negative = 100 * mean(r < 0)), by = promoter][, cell := cell]
  gl <- gp[order(p)][, .(n_cpg = .N, p_gene = pmin(1, p[1] * .N)), by = gene][, fdr_gene := p.adjust(p_gene, "BH")][, coupled := fdr_gene < 0.05]
  gl[, `:=`(mean_expr = rowMeans(X[gene, ]), sd_expr = sqrt(rv(X[gene, , drop = FALSE])))]
  q3 <- function(v) cut(v, unique(quantile(v, 0:3 / 3)), include.lowest = TRUE, labels = FALSE)
  gl[, stratum := paste(q3(log(n_cpg)), q3(mean_expr), q3(sd_expr))]
  test_genes <- unique(s00$gene); bgd <- gl[!gene %in% test_genes]
  pools <- lapply(setNames(unique(gl$stratum), unique(gl$stratum)), function(st) { p <- bgd[stratum == st, gene]; if (length(p) >= 5) p else bgd[startsWith(stratum, paste0(substr(st, 1, 1), " ")), gene] })
  cof <- setNames(gl$coupled, gl$gene)
  h1 <- rbindlist(lapply(c("A", "A_core", "B", "C"), function(s) { g <- gl[gene %in% s00[set == s, gene]]; if (!nrow(g)) return(NULL)
    need <- g[, .N, by = stratum]; obs <- mean(g$coupled)
    nul <- replicate(NPERM_H1, mean(cof[unlist(lapply(seq_len(nrow(need)), function(i) { p <- pools[[need$stratum[i]]]; p[sample.int(length(p), need$N[i], replace = length(p) < need$N[i])] }))]))
    data.table(cell, set = s, n = nrow(g), coupled = sum(g$coupled), pct = 100 * obs, null_pct = 100 * mean(nul), p_perm = (1 + sum(nul >= obs)) / (NPERM_H1 + 1)) }))
  A <- s00[set == "A"]
  t2 <- rbindlist(lapply(A$gene, function(g) { cc <- intersect(dcp[gene == g, cpg], rownames(Rm)); if (!length(cc) || !g %in% rownames(Rx)) return(NULL)
    sc <- colMeans(Rm[cc, , drop = FALSE]); sc <- sc / sqrt(sum(sc^2)); r <- sum(Rx[g, ] * sc); data.table(gene = g, r = r, p = pr(r)) }))
  t2 <- merge(t2, A[, .(gene, expected_sign)], by = "gene"); t2[, match := sign(r) == expected_sign]
  h1dir <- data.table(cell, n = nrow(t2), sign_match = sum(t2$match), pct = 100 * mean(t2$match), p_binom = binom.test(sum(t2$match), nrow(t2))$p.value,
                      n_nominal = sum(t2$p < 0.05), n_fdr05 = sum(p.adjust(t2$p, "BH") < 0.05))

  ## ---------------- H2: RA vs DC classification ----------------
  gene_meth <- function(genes) { l <- lapply(genes, function(g) { cc <- intersect(dcp[gene == g, cpg], rownames(Mv))
      if (!length(cc)) cc <- g2c[gene == g & promoter == TRUE, cpg]; if (!length(cc)) cc <- g2c[gene == g, cpg]
      if (length(cc)) colMeans(Mv[cc, , drop = FALSE]) else NULL }); names(l) <- genes; l <- l[!sapply(l, is.null)]
    if (length(l)) { m <- do.call(rbind, l); rownames(m) <- paste0("M_", names(l)); t(m) } else NULL }
  feat <- function(sname, genes) { ge <- intersect(genes, rownames(X)); E <- t(X[ge, , drop = FALSE]); colnames(E) <- paste0("E_", ge)
    M <- if (sname == "METH_PANEL") { cp <- intersect(unique(mp$cpg), rownames(Mv)); m <- t(Mv[cp, , drop = FALSE]); colnames(m) <- paste0("M_", cp); m } else gene_meth(genes)
    list(E = E, M = M) }
  C <- model.matrix(~ age + female, data = ann)[, -1]
  fit_pred <- function(Xtr, ytr, Xte, pen) { mu <- colMeans(Xtr); s <- apply(Xtr, 2, sd); s[s == 0] <- 1
    Xtr <- sweep(sweep(Xtr, 2, mu), 2, s, "/"); Xte <- sweep(sweep(Xte, 2, mu), 2, s, "/")
    f <- tryCatch(cv.glmnet(Xtr, ytr, family = "binomial", alpha = 0.5, nfolds = 5, penalty.factor = pen, foldid = strat_folds(ytr)), error = function(e) NULL)
    if (is.null(f)) rep(mean(ytr), nrow(Xte)) else as.numeric(predict(f, Xte, s = "lambda.min", type = "response")) }
  cv_one <- function(F, yy, folds, model, dd = FALSE) { p <- numeric(n)
    for (k in 1:5) { tr <- folds != k
      if (model == "clinical") { df <- data.frame(y = yy, C); f <- suppressWarnings(glm(y ~ ., data = df[tr, ], family = binomial)); p[!tr] <- predict(f, df[!tr, ], type = "response"); next }
      if (dd) {                                                                   # data-driven: top genes / CpGs chosen in the training fold only
        ge <- if (model %in% c("expr", "both")) names(sort(-abs(rowt(X[, tr, drop = FALSE], yy[tr]))))[1:K_DD] else character()
        cp <- if (model %in% c("meth", "both")) names(sort(-abs(rowt(Mv[, tr, drop = FALSE], yy[tr]))))[1:K_DD] else character()
        B <- cbind(C, t(X[ge, , drop = FALSE]), t(Mv[cp, , drop = FALSE]))
      } else B <- switch(model, expr = cbind(C, F$E), meth = cbind(C, F$M), both = cbind(C, F$E, F$M))
      pen <- c(rep(0, ncol(C)), rep(1, ncol(B) - ncol(C)))
      p[!tr] <- fit_pred(B[tr, , drop = FALSE], yy[tr], B[!tr, , drop = FALSE], pen) }
    auc(yy, p) }
  run_set <- function(F, yy, R, models = c("clinical", "expr", "meth", "both"), dd = FALSE) { folds <- replicate(R, strat_folds(yy), simplify = FALSE)
    rbindlist(lapply(models, function(mn) data.table(model = mn, rep = seq_len(R), auc = sapply(folds, function(f) cv_one(F, yy, f, mn, dd))))) }
  sets <- split(s04$gene, s04$set); FE <- lapply(setNames(names(sets), names(sets)), function(s) feat(s, sets[[s]]))
  jobs <- c(names(sets), "DATA_DRIVEN")
  H2 <- rbindlist(mclapply(seq_along(jobs), function(i) { set.seed(100 + i); s <- jobs[i]
    r <- if (s == "DATA_DRIVEN") run_set(NULL, y, R_MAIN, dd = TRUE) else run_set(FE[[s]], y, R_MAIN); r[, set := s] }, mc.cores = CORES))
  H2[, cell := cell]
  nfeat <- rbindlist(lapply(names(FE), function(s) data.table(cell, set = s, n_expr = ncol(FE[[s]]$E), n_meth = if (is.null(FE[[s]]$M)) 0L else ncol(FE[[s]]$M))))
  cmp <- H2[, { w <- dcast(.SD, rep ~ model, value.var = "auc")
    rbindlist(lapply(list(c("both", "expr"), c("both", "meth"), c("expr", "clinical"), c("meth", "clinical"), c("both", "clinical")), function(k)
      as.data.table(as.list(nb_test(w[[k[1]]], w[[k[2]]])))[, comparison := paste(k, collapse = "_vs_")])) }, by = .(cell, set)]
  univ <- intersect(rownames(X), unique(g2c$gene))
  nulls <- rbindlist(lapply(c("A", "MR39", "TX_PANEL"), function(s) { k <- ncol(FE[[s]]$E)
    v <- unlist(mclapply(seq_len(N_NULL), function(j) { set.seed(5000 + j); F <- feat("random", sample(univ, k)); mean(run_set(F, y, R_NULL, "both")$auc) }, mc.cores = CORES))
    obs <- H2[set == s & model == "both", mean(auc)]; data.table(cell, set = s, k, observed_both = obs, null_mean = mean(v), null_95 = quantile(v, 0.95), p_emp = (1 + sum(v >= obs)) / (N_NULL + 1)) }))
  perm <- unlist(mclapply(seq_len(N_PERM), function(j) { set.seed(9000 + j); mean(run_set(FE$A, sample(y), 2, "both")$auc) }, mc.cores = CORES))
  nulls <- rbind(nulls, data.table(cell, set = "label permutation (A, both)", k = ncol(FE$A$E), observed_both = H2[set == "A" & model == "both", mean(auc)],
                                   null_mean = mean(perm), null_95 = quantile(perm, 0.95), p_emp = (1 + sum(perm >= H2[set == "A" & model == "both", mean(auc)])) / (N_PERM + 1)))
  list(R = R, H1 = h1, H1pc = pc, H1dir = h1dir, H2 = H2, H2cmp = cmp, H2null = nulls, nfeat = nfeat)
}

out <- lapply(c("CD4", "B"), run_cell)
for (k in names(out[[1]])) fwrite(rbindlist(lapply(out, `[[`, k)), file.path(TAB, sprintf("07_%s.csv", k)))
fmt <- function(x) x[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)]
cat("\n===== R: replication of discovery direction (RA vs disease controls) =====\n"); print(fmt(rbindlist(lapply(out, `[[`, "R"))))
cat("\n===== H1: positive control =====\n"); print(fmt(rbindlist(lapply(out, `[[`, "H1pc"))))
cat("\n===== H1: coupling enrichment =====\n"); print(fmt(rbindlist(lapply(out, `[[`, "H1"))))
cat("\n===== H1: direction at discovery DMRs (set A) =====\n"); print(fmt(rbindlist(lapply(out, `[[`, "H1dir"))))
H2 <- rbindlist(lapply(out, `[[`, "H2"))
cat("\n===== H2: AUC RA vs DC (mean of", R_MAIN, "repeats) =====\n"); print(dcast(H2[, .(auc = round(mean(auc), 3)), by = .(cell, set, model)], cell + set ~ model, value.var = "auc"))
cat("\n===== H2: comparisons (Nadeau-Bengio) =====\n"); print(fmt(rbindlist(lapply(out, `[[`, "H2cmp")))[, .(cell, set, comparison, dAUC, lo, hi, p)])
cat("\n===== H2: nulls =====\n"); print(fmt(rbindlist(lapply(out, `[[`, "H2null"))))
say("DONE")
