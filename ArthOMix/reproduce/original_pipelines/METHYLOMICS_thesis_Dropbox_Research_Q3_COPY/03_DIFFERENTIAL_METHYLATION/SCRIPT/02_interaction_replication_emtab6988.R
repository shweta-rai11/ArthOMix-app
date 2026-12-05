#!/usr/bin/env Rscript
# 02_interaction_replication_emtab6988.R -- external replication of the
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(limma); library(EpiDISH); library(ggplot2) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
eps <- 1e-6

STAGE_DIR <- file.path(ROOT, "03_DIFFERENTIAL_METHYLATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")

## ---- 1. discovery results ---------------------------------------------------------
gpi    <- fread(file.path(DIR$tab, "gene_panel_interaction.csv"))
tt_int <- fread(file.path(DIR$tab, "interaction_dmp_full.csv"))
setorder(tt_int, p_bacon)
panel <- gpi$cpg
log(sprintf("discovery: %d interaction CpGs at fdr_bacon<0.05; %d CpGs in the genome-wide interaction table", length(panel), nrow(tt_int)))

## ---- 2. E-MTAB-6988, both sexes ---------------------------------------------------
data("centDHSbloodDMC.m", package = "EpiDISH", envir = environment())
ref <- centDHSbloodDMC.m
load_sex <- function(sex_tag) {
  x <- readRDS(file.path(DIR$proc, sprintf("emtab6988_external_%s_fullbeta.rds", sex_tag)))
  keep <- intersect(rownames(x$beta), union(tt_int$cpg, rownames(ref)))
  list(beta = x$beta[keep, , drop = FALSE], pheno = as.data.table(x$pheno)[, .(sample_name, family_id, group, sex_km)])
}
fe <- load_sex("female"); ma <- load_sex("male")
common_rows <- intersect(rownames(fe$beta), rownames(ma$beta))
beta  <- cbind(fe$beta[common_rows, ], ma$beta[common_rows, ])
pheno <- rbind(fe$pheno, ma$pheno)
rm(fe, ma); gc()
stopifnot(identical(colnames(beta), pheno$sample_name))
log(sprintf("E-MTAB-6988: %d samples (%s), %d probes retained", nrow(pheno),
            paste(names(table(pheno$sex_km)), table(pheno$sex_km), sep = "=", collapse = ", "), nrow(beta)))

## ---- 3. cell fractions (same method as discovery: EpiDISH RPC, Reinius) -----------
ref_common <- intersect(rownames(beta), rownames(ref))
stopifnot(length(ref_common) >= 100)
frac <- epidish(beta.m = beta[ref_common, ], ref.m = ref[ref_common, ], method = "RPC")$estF
ref_ct <- names(which.max(colMeans(frac)))
adj_ct <- setdiff(colnames(frac), ref_ct)
log(sprintf("cell fractions from %d/%d reference probes; %s is the implicit reference; adjusting for: %s",
            length(ref_common), nrow(ref), ref_ct, paste(adj_ct, collapse = ", ")))

## ---- 4. within-pair differences (RA twin - healthy co-twin) -----------------------
pairs <- dcast(pheno, family_id + sex_km ~ group, value.var = "sample_name")
stopifnot(!anyNA(pairs$RA), !anyNA(pairs$Control), !anyDuplicated(pairs$family_id))
pairs[, sex := factor(sex_km, levels = c("F", "M"))]
log(sprintf("complete discordant pairs: %d female, %d male", sum(pairs$sex == "F"), sum(pairs$sex == "M")))

test_cpgs <- intersect(tt_int$cpg, rownames(beta))
missing_panel <- setdiff(panel, test_cpgs)
if (length(missing_panel) > 0) log(sprintf("WARNING: %d panel CpG(s) absent from E-MTAB-6988: %s", length(missing_panel), paste(missing_panel, collapse = ", ")))
b <- pmin(pmax(beta[test_cpgs, ], eps), 1 - eps)
D_beta <- b[, pairs$RA] - b[, pairs$Control]
M <- log2(b / (1 - b)); rm(b)
D_M <- M[, pairs$RA] - M[, pairs$Control]; rm(M); gc()
D_frac <- frac[pairs$RA, adj_ct] - frac[pairs$Control, adj_ct]
colnames(D_M) <- colnames(D_beta) <- rownames(D_frac) <- pairs$family_id

## ---- 5. interaction in the paired design ------------------------------------------
design_adj   <- model.matrix(~ sex + D_frac, data = pairs)
design_unadj <- model.matrix(~ sex, data = pairs)
fit_adj   <- eBayes(lmFit(D_M, design_adj))
fit_unadj <- eBayes(lmFit(D_M, design_unadj))
fit_beta  <- lmFit(D_beta, design_adj)          # same model on the beta scale, for interpretable effect sizes only

res <- data.table(cpg = rownames(D_M),
                  rep_logFC_adj = fit_adj$coefficients[, "sexM"],   rep_t_adj = fit_adj$t[, "sexM"],     rep_p_adj = fit_adj$p.value[, "sexM"],
                  rep_logFC_unadj = fit_unadj$coefficients[, "sexM"], rep_t_unadj = fit_unadj$t[, "sexM"], rep_p_unadj = fit_unadj$p.value[, "sexM"],
                  rep_dbeta_int = fit_beta$coefficients[, "sexM"],
                  rep_dbeta_int_se = fit_beta$stdev.unscaled[, "sexM"] * fit_beta$sigma,
                  rep_dbeta_female = rowMeans(D_beta[, pairs$sex == "F"]),
                  rep_dbeta_male   = rowMeans(D_beta[, pairs$sex == "M"]))
res <- merge(tt_int[, .(cpg, disc_t = t, disc_p_raw = p_raw, disc_p_bacon = p_bacon, disc_fdr_bacon = fdr_bacon)], res, by = "cpg")
setorder(res, disc_p_bacon)          # the panel's own selection criterion
res[, disc_rank := .I]
# one-sided p in the discovery direction, from the two-sided moderated-t p
one_sided <- function(p2, t_rep, t_disc) ifelse(sign(t_rep) == sign(t_disc), p2 / 2, 1 - p2 / 2)
res[, `:=`(concordant_adj   = sign(rep_t_adj)   == sign(disc_t), p1_adj   = one_sided(rep_p_adj,   rep_t_adj,   disc_t),
           concordant_unadj = sign(rep_t_unadj) == sign(disc_t), p1_unadj = one_sided(rep_p_unadj, rep_t_unadj, disc_t))]
res[, concordant_strict := concordant_adj & sign(rep_dbeta_int) == sign(disc_t)]
stopifnot(setequal(res[disc_rank <= length(panel), cpg], panel))

## ---- 6. the 16-CpG panel -----------------------------------------------------------
pr <- merge(gpi[, .(cpg, gene, dominant_sex, disc_dbeta_female = dbeta_female, disc_dbeta_male = dbeta_male)], res, by = "cpg")
pr[, disc_dbeta_int := disc_dbeta_male - disc_dbeta_female]
pr[, p1_adj_bonf := pmin(1, p1_adj * .N)]
setorder(pr, disc_rank)
fwrite(pr[, .(cpg, gene, dominant_sex, disc_rank, disc_p_raw, disc_fdr_bacon, disc_dbeta_female, disc_dbeta_male, disc_dbeta_int,
              rep_dbeta_female, rep_dbeta_male, rep_dbeta_int, rep_dbeta_int_se, concordant_adj, concordant_strict, p1_adj, p1_adj_bonf,
              concordant_unadj, p1_unadj)],
       file.path(DIR$tab, "interaction_replication_emtab6988.csv"))
print(pr[, .(cpg, gene, dominant_sex, disc_dbeta_int = round(disc_dbeta_int, 4), rep_dbeta_int = round(rep_dbeta_int, 4),
             concordant_adj, concordant_strict, p1_adj = signif(p1_adj, 3), concordant_unadj, p1_unadj = signif(p1_unadj, 3))])

## ---- 7. permutation null: shuffle sex across pairs ------------------------------
K <- c(16, 100, 1000, 10000)
top <- res[disc_rank <= max(K)]
Dm <- D_M[top$cpg, ]; Db <- D_beta[top$cpg, ]; s_disc <- sign(top$disc_t)
sex_weights <- function(sex_vec) { X <- cbind(1, as.numeric(sex_vec == "M"), D_frac); (solve(crossprod(X)) %*% t(X))[2, ] }
conc_stats <- function(sex_vec) {
  w <- sex_weights(sex_vec); eM <- as.numeric(Dm %*% w); eB <- as.numeric(Db %*% w)
  ok <- sign(eM) == s_disc; strict <- ok & sign(eB) == s_disc
  c(setNames(sapply(K, function(k) sum(ok[seq_len(k)])), paste0("conc_top", K)),
    strict_top16 = sum(strict[1:16]),
    rho_top16 = suppressWarnings(cor(pr$disc_dbeta_int, eB[match(pr$cpg, top$cpg)], method = "spearman")))
}
obs <- conc_stats(pairs$sex)
set.seed(PARAM$seed); B <- 5000
perm <- t(replicate(B, conc_stats(sample(pairs$sex))))
perm_p <- sapply(names(obs), function(nm) (1 + sum(perm[, nm] >= obs[[nm]])) / (B + 1))

topk <- data.table(top_k = K, n_concordant = obs[paste0("conc_top", K)], prop_concordant = obs[paste0("conc_top", K)] / K,
                   perm_null_mean_prop = colMeans(perm[, paste0("conc_top", K)]) / K,
                   perm_null_95pct_prop = apply(perm[, paste0("conc_top", K)], 2, quantile, 0.95) / K,
                   perm_p_one_sided = perm_p[paste0("conc_top", K)])
fwrite(topk, file.path(DIR$tab, "interaction_replication_emtab6988_topk_concordance.csv"))
print(topk)

summ <- data.table(n_cpgs = nrow(pr), n_female_pairs = sum(pairs$sex == "F"), n_male_pairs = sum(pairs$sex == "M"),
                   n_concordant_adj = sum(pr$concordant_adj), perm_p_concordant_adj = perm_p[["conc_top16"]],
                   n_concordant_strict = sum(pr$concordant_strict), perm_p_concordant_strict = perm_p[["strict_top16"]],
                   n_concordant_unadj = sum(pr$concordant_unadj),
                   n_p1_lt_0.05 = sum(pr$p1_adj < 0.05), n_bonferroni = sum(pr$p1_adj_bonf < 0.05),
                   spearman_rho = obs[["rho_top16"]], perm_p_spearman = perm_p[["rho_top16"]], n_permutations = B)
fwrite(summ, file.path(DIR$tab, "interaction_replication_emtab6988_summary.csv"))
print(t(summ))

## ---- 8. figure ---------------------------------------------------------------------
pr[, label := ifelse(gene == "" | is.na(gene), cpg, sprintf("%s (%s)", cpg, gene))]
g <- ggplot(pr, aes(disc_dbeta_int, rep_dbeta_int, colour = concordant_strict)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(ymin = rep_dbeta_int - 1.96 * rep_dbeta_int_se, ymax = rep_dbeta_int + 1.96 * rep_dbeta_int_se), width = 0, alpha = 0.6) +
  geom_point(size = 2.6) +
  scale_colour_manual(values = c(`TRUE` = "#1b7837", `FALSE` = "#b2182b"), labels = c(`TRUE` = "same direction", `FALSE` = "opposite direction"), name = NULL) +
  labs(x = expression("Discovery (GSE42861): " * Delta * beta[male] - Delta * beta[female]),
       y = expression("Replication (E-MTAB-6988 twin pairs): " * Delta * beta[male] - Delta * beta[female])) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
g <- if (requireNamespace("ggrepel", quietly = TRUE)) g + ggrepel::geom_text_repel(aes(label = label), size = 2.6, show.legend = FALSE, max.overlaps = Inf) else
  g + geom_text(aes(label = label), size = 2.6, vjust = -0.8, show.legend = FALSE)
ggsave(file.path(DIR$fig, "interaction_replication_emtab6988.png"), g, width = 7.5, height = 6.5, dpi = 300)
log("DONE.")
