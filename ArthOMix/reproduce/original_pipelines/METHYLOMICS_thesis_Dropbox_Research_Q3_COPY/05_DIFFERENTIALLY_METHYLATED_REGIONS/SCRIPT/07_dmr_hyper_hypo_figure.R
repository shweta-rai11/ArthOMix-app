#!/usr/bin/env Rscript
# 07_dmr_hyper_hypo_figure.R -- direction of effect in the sex-stratified region
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2); library(grid); library(ChAMPdata) })
set.seed(PARAM$seed)
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

P_SUGGESTIVE <- 1e-3
COL_SEX   <- c(Female = "#8E4BA8", Male = "#2E9D5B")
COL_GROUP <- c(Control = "#0072B2", RA = "#D55E00")
PROMOTER <- c("TSS1500", "TSS200", "5'UTR", "1stExon"); GENEBODY <- c("Body", "3'UTR")
DIRS <- c("Hyper in RA", "Hypo in RA")

## ---- 1. regions and annotation -------------------------------------------------------
reg <- rbindlist(lapply(c(Female = "female", Male = "male"), function(s)
  fread(file.path(DIR$tab, sprintf("dmrff_%s_full.csv", s)))), idcol = "Sex")
reg <- reg[n_cpgs >= 2 & p_region < P_SUGGESTIVE]
reg[, `:=`(direction = factor(ifelse(z > 0, DIRS[1], DIRS[2]), levels = DIRS), is_dmr = q_bh_alltests < 0.05,
           id = sprintf("%s:%s:%d-%d", Sex, chr, start, end))]

data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
gene_ctx <- function(f) fifelse(f %in% PROMOTER, "Promoter", fifelse(f %in% GENEBODY, "Gene body", "Intergenic"))
cgi_lab  <- c(island = "CpG island", shore = "Shore", shelf = "Shelf", opensea = "Open sea")
cpg_long <- reg[, .(cpg = unlist(strsplit(cpgs, ";"))), by = .(Sex, id, direction)]
cpg_long[, `:=`(gene = as.character(pf[cpg, "gene"]), gene_context = gene_ctx(as.character(pf[cpg, "feature"])), cgi = cgi_lab[as.character(pf[cpg, "cgi"])])]
tested <- readRDS(F$dmp_sva_rds)$female$cpg            # the 412,492 CpGs every stratum tested
bg <- data.table(gene_context = gene_ctx(as.character(pf[tested, "feature"])), cgi = cgi_lab[as.character(pf[tested, "cgi"])])

## ---- 2. covariate-adjusted methylation of the DMRs (cached) -----------------------------
dmr <- reg[is_dmr == TRUE]
cache <- file.path(DIR$proc, "dmrff_dmr_adjusted.rds")
adj <- if (file.exists(cache)) readRDS(cache) else NULL
if (is.null(adj) || !setequal(unique(adj$id), dmr$id)) {
  suppressMessages({ library(limma); library(sva); library(matrixStats) })
  logmsg("computing covariate-adjusted methylation of the DMRs (re-estimates the surrogate variables; cached afterwards)")
  beta  <- readRDS(F$beta_rds); pheno <- readRDS(F$pheno_celltype_rds); dmp <- readRDS(F$dmp_sva_rds)
  celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
  pheno <- pheno[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))][gsm %in% train_gsms()]
  pheno[, group := factor(group, levels = c("Control", "RA"))][, smoking := factor(smoking)]
  adj_ct <- setdiff(celltypes, names(which.max(sapply(celltypes, function(ct) mean(pheno[[ct]])))))
  adj <- rbindlist(lapply(c("Female", "Male"), function(sx) {
    ph <- droplevels(pheno[sex == substr(sx, 1, 1)])
    Ms <- pmin(pmax(beta[, ph$gsm], 1e-6), 1 - 1e-6); Ms <- log2(Ms / (1 - Ms)); gc()
    mod  <- model.matrix(as.formula(paste("~ group + age + smoking +", paste(adj_ct, collapse = " + "))), data = ph)
    mod0 <- mod[, colnames(mod) != "groupRA", drop = FALSE]
    topv <- order(matrixStats::rowVars(Ms), decreasing = TRUE)[1:20000]
    sv <- sva::sva(Ms[topv, ], mod = mod, mod0 = mod0, n.sv = if (sx == "Female") dmp$n_sv_female else dmp$n_sv_male, method = "irw", B = 5)$sv
    Z  <- scale(cbind(mod0[, -1, drop = FALSE], sv), center = TRUE, scale = FALSE)       # nuisance terms, centred
    X  <- cbind(1, groupRA = mod[, "groupRA"], Z)
    rbindlist(lapply(seq_len(nrow(dmr[Sex == sx])), function(i) {
      r <- dmr[Sex == sx][i]; k <- strsplit(r$cpgs, ";")[[1]]
      Mk <- Ms[k, , drop = FALSE]
      B  <- t(qr.solve(X, t(Mk)))                                                          # CpG x coefficient
      Ma <- Mk - B[, -(1:2), drop = FALSE] %*% t(Z)                                        # remove nuisance, keep level and group
      data.table(Sex = sx, id = r$id, gsm = ph$gsm, group = as.character(ph$group), beta_adj = colMeans(2^Ma / (1 + 2^Ma)))
    }))
  }))
  rm(beta); gc(); saveRDS(adj, cache)
}

## ---- 3. house style: thin black axes, no grid, no fills that shout ------------------------------
theme_fig <- theme_classic(base_size = 8, base_family = "Helvetica") +
  theme(axis.line = element_line(colour = "black", linewidth = 0.35), axis.ticks = element_line(colour = "black", linewidth = 0.35),
        axis.ticks.length = unit(1.2, "mm"), axis.text = element_text(colour = "black", size = 7.5), axis.title = element_text(colour = "black", size = 8),
        strip.background = element_blank(), strip.text = element_text(colour = "black", size = 8, margin = margin(1, 0, 3, 0)),
        legend.position = "top", legend.title = element_blank(), legend.key.size = unit(2.8, "mm"), legend.text = element_text(size = 7.5),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -5, 0), legend.spacing.x = unit(1, "mm"),
        plot.margin = margin(16, 8, 4, 16), panel.spacing = unit(4, "mm"))
box_layers <- function(w = 0.6) list(
  stat_boxplot(geom = "errorbar", width = w * 0.45, linewidth = 0.35, position = position_dodge(0.75)),
  geom_boxplot(width = w, outlier.shape = NA, linewidth = 0.35, alpha = 0.55, position = position_dodge(0.75)))

## ---- 4. A: counts -----------------------------------------------------------------------------------
cnt <- reg[, .N, by = .(Sex, direction)]
pA <- ggplot(cnt, aes(direction, N, fill = Sex)) + geom_col(position = position_dodge(0.72), width = 0.62, colour = "black", linewidth = 0.3) +
  geom_text(aes(label = N), position = position_dodge(0.72), vjust = -0.5, size = 2.5) +
  scale_fill_manual(values = COL_SEX) + scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL, y = "Number of regions") + theme_fig

## ---- 5. B: size of the difference ----------------------------------------------------------------------
pB <- ggplot(reg, aes(direction, mean_dbeta, fill = Sex, colour = Sex)) + geom_hline(yintercept = 0, linewidth = 0.3, linetype = 2, colour = "grey40") +
  box_layers() + scale_fill_manual(values = COL_SEX) + scale_colour_manual(values = COL_SEX) +
  coord_cartesian(ylim = range(reg[, boxplot.stats(mean_dbeta)$stats[c(1, 5)], by = .(Sex, direction)]$V1) * 1.1) +   # whisker range; outliers are not drawn
  labs(x = NULL, y = expression(Delta * beta ~ "(RA" - "Control)")) + theme_fig

enr <- rbindlist(lapply(c("gene_context", "cgi"), function(col) {
  d <- cpg_long[, .N, by = c("Sex", "direction", col)]; setnames(d, col, "cat"); d[, obs := N / sum(N), by = .(Sex, direction)]
  b <- bg[, .N, by = col]; setnames(b, col, "cat"); b[, exp := N / sum(N)]
  merge(d, b[, .(cat, exp)], by = "cat")[, block := if (col == "cgi") "CpG-island context" else "Gene context"]
}))
enr[, `:=`(log2enr = log2(obs / exp), cat = factor(cat, levels = rev(c("Promoter", "Gene body", "Intergenic", cgi_lab))),
           block = factor(block, levels = c("Gene context", "CpG-island context")), set = interaction(Sex, direction, sep = ", ", lex.order = TRUE))]

## ---- 7. C: genes shared between the sexes ---------------------------------------------------------------------
gs <- rbindlist(lapply(DIRS, function(dr) {
  g <- cpg_long[direction == dr & !is.na(gene) & gene != ""]; a <- unique(g[Sex == "Female", gene]); b <- unique(g[Sex == "Male", gene])
  logmsg(sprintf("%s genes: female only %d, both %d, male only %d", dr, length(setdiff(a, b)), length(intersect(a, b)), length(setdiff(b, a))))
  data.table(direction = dr, set = c("Female only", "Both sexes", "Male only"), N = c(length(setdiff(a, b)), length(intersect(a, b)), length(setdiff(b, a))))
}))
gs[, `:=`(set = factor(set, levels = c("Female only", "Both sexes", "Male only")), direction = factor(direction, levels = DIRS))]
pC <- ggplot(gs, aes(set, N, fill = set)) + geom_col(width = 0.62, colour = "black", linewidth = 0.3) + geom_text(aes(label = N), vjust = -0.5, size = 2.5) +
  facet_wrap(~direction) + scale_fill_manual(values = c("Female only" = COL_SEX[["Female"]], "Both sexes" = "grey55", "Male only" = COL_SEX[["Male"]])) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) + labs(x = NULL, y = "Genes with a region") + theme_fig +
  theme(legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1))

## ---- 8. D: the nine DMRs, every sample shown ----------------------------------------------------------------------
sci <- function(p) { e <- floor(log10(p)); sprintf("italic(P) == \"%.1f\" %%*%% 10^%d", p / 10^e, e) }
dmr <- dmr[order(Sex, p_region)]
dmr[, panel := factor(id, levels = id)]
strip <- setNames(sprintf("%s\n%s, %d CpGs", sub(";.*$", "", dmr$genes), dmr$Sex, dmr$n_cpgs), dmr$id)
adj <- merge(adj, dmr[, .(id, panel)], by = "id")
ann <- merge(adj[, .(y = max(beta_adj) + 0.10 * diff(range(beta_adj))), by = panel], dmr[, .(panel, lab = sci(p_region))], by = "panel")
pD <- ggplot(adj, aes(group, beta_adj, fill = group, colour = group)) +
  geom_point(position = position_jitter(width = 0.17, height = 0, seed = PARAM$seed), size = 0.35, alpha = 0.45, stroke = 0) +
  box_layers(0.55) + geom_text(data = ann, aes(x = 1.5, y = y, label = lab), parse = TRUE, inherit.aes = FALSE, size = 2.5) +
  facet_wrap(~panel, ncol = 5, scales = "free_y", labeller = as_labeller(strip)) +
  scale_fill_manual(values = COL_GROUP) + scale_colour_manual(values = COL_GROUP) + scale_y_continuous(expand = expansion(mult = c(0.05, 0.08))) +
  labs(x = NULL, y = "Covariate-adjusted region methylation (beta)") + theme_fig +
  theme(strip.text = element_text(face = "italic", size = 8, lineheight = 0.95), plot.margin = margin(16, 8, 4, 16))

summ <- reg[, .(n_regions = .N, n_dmr_q05 = sum(is_dmr), median_n_cpgs = as.numeric(median(n_cpgs)), median_raw_dbeta = median(mean_dbeta),
                n_raw_dbeta_opposite_sign = sum(sign(mean_dbeta) != sign(z))), by = .(Sex, direction)][order(Sex, direction)]
summ <- merge(summ, dcast(enr, Sex + direction ~ cat, value.var = "log2enr", fun.aggregate = function(x) round(x[1], 2)), by = c("Sex", "direction"))
fwrite(summ, file.path(DIR$tab, "dmrff_hyper_hypo_summary.csv"))
fwrite(adj[, .(n = .N, mean_adj_beta = mean(beta_adj), sd = sd(beta_adj)), by = .(panel, group)], file.path(DIR$tab, "dmrff_dmr_adjusted_group_means.csv"))

top_h <- 0.37
box <- list(A = c(0, 1 - top_h, 0.26, top_h), B = c(0.26, 1 - top_h, 0.30, top_h), C = c(0.56, 1 - top_h, 0.44, top_h), D = c(0, 0, 1, 1 - top_h))
panels <- list(A = pA, B = pB, C = pC, D = pD)
png(file.path(DIR$fig, "fig_dmr_hyper_hypo.png"), FIG$w, FIG$h, res = FIG$res)
grid.newpage()
for (k in names(box)) { b <- box[[k]]
  pushViewport(viewport(x = b[1], y = b[2], width = b[3], height = b[4], just = c("left", "bottom")))
  grid.draw(ggplotGrob(panels[[k]]))
  grid.text(k, x = unit(1.5, "mm"), y = unit(1, "npc") - unit(1.5, "mm"), just = c("left", "top"), gp = gpar(fontsize = 11, fontface = "bold"))
  popViewport() }
dev.off()
logmsg("wrote FIGURE/fig_dmr_hyper_hypo.png")
