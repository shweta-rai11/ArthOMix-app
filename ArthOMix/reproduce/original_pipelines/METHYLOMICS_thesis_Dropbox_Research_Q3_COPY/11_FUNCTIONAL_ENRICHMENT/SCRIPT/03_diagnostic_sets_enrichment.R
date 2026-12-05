#!/usr/bin/env Rscript
# 03_diagnostic_sets_enrichment.R -- GO (BP, MF, CC) and KEGG over-representation
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(missMethyl); library(ggplot2); library(patchwork); library(stringr) })
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "11_FUNCTIONAL_ENRICHMENT")
OUT_TAB <- file.path(STAGE_DIR, "TABLE", "diagnostic_sets"); OUT_FIG <- file.path(STAGE_DIR, "FIGURE")
dir.create(OUT_TAB, showWarnings = FALSE, recursive = TRUE); dir.create(OUT_FIG, showWarnings = FALSE, recursive = TRUE)
T03 <- file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE"); T04 <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE")
T07 <- file.path(ROOT, "07_MODULE_DMR_CONVERGENCE", "TABLE"); T10 <- file.path(ROOT, "10_DIAGNOSTIC_CLASSIFICATION", "TABLE")
dmp <- readRDS(F$dmp_sva_rds)$female; universe <- if ("cpg" %in% names(dmp)) dmp$cpg else rownames(dmp)
one <- function(pat) { f <- Sys.glob(file.path(T07, pat)); stopifnot(length(f) == 1); f }
inter <- fread(file.path(T03, "gene_panel_interaction.csv"))

sets <- list(   # order = row order of the composite figure
  pool_female                 = list(cpgs = fread(one("*_module_x_dmr_common_probes_female.csv"))$cpg,
                                     label = "Module x DMR pool, female", n_label = "864 CpGs"),
  pool_male                   = list(cpgs = fread(one("*_module_x_dmr_common_probes_male.csv"))$cpg,
                                     label = "Module x DMR pool, male", n_label = "733 CpGs"),
  majority_female             = list(cpgs = fread(file.path(T10, "Figure1_FEMALE_panel_cpgs.csv"))[n_votes >= 2, cpg],
                                     label = "Majority-vote panel, female", n_label = "84 CpGs"),
  majority_male               = list(cpgs = fread(file.path(T10, "Figure1_MALE_panel_cpgs.csv"))[n_votes >= 2, cpg],
                                     label = "Majority-vote panel, male", n_label = "54 CpGs"),
  interaction_female_dominant = list(cpgs = inter[dominant_sex == "F", cpg], label = "Interaction CpGs, female-dominant", n_label = "9 CpGs"),
  interaction_male_dominant   = list(cpgs = inter[dominant_sex == "M", cpg], label = "Interaction CpGs, male-dominant", n_label = "7 CpGs"),
  interaction_all16           = list(cpgs = inter$cpg, label = "Interaction CpGs, combined", n_label = "16 CpGs"),
  sv_dmp_combined17           = list(cpgs = fread(file.path(T04, "DMP_COMBINED_SVA.csv"))$probe_id,
                                     label = "SV-adjusted DMP CpGs, combined", n_label = "17 CpGs"))
for (nm in names(sets)) { sets[[nm]]$cpgs <- unique(sets[[nm]]$cpgs)
  stopifnot(all(sets[[nm]]$cpgs %in% universe)); logmsg(sprintf("%s: %d CpGs", nm, length(sets[[nm]]$cpgs))) }

COLLS <- c("GO_BP", "GO_MF", "GO_CC", "KEGG"); res <- list(); summ <- list()
REUSE <- Sys.getenv("REUSE") == "1"
for (nm in names(sets)) {
  s <- sets[[nm]]
  n_genes <- tryCatch(length(unique(unlist(getMappedEntrezIDs(sig.cpg = s$cpgs, all.cpg = universe, array.type = "450K")$sig.eg))), error = function(e) NA_integer_)
  for (coll in c("GO", "KEGG")) {
    if (REUSE) { for (key in if (coll == "GO") c("GO_BP", "GO_MF", "GO_CC") else "KEGG") { d <- fread(file.path(OUT_TAB, sprintf("enrichment_%s_%s.csv", nm, key))); res[[paste(nm, key)]] <- d
        summ[[paste(nm, key)]] <- data.table(set = nm, collection = key, n_cpgs = length(s$cpgs), n_genes_mapped = n_genes, n_terms = nrow(d), n_p05 = sum(d$P.DE < 0.05), n_fdr05 = sum(d$FDR < 0.05), top_term = d$term[1], top_P = signif(d$P.DE[1], 3), top_FDR = signif(min(d$FDR), 3)) }
      next }
    r <- tryCatch(suppressMessages(gometh(sig.cpg = s$cpgs, all.cpg = universe, collection = coll, array.type = "450K", plot.bias = FALSE, prior.prob = TRUE)),
                  error = function(e) { logmsg(sprintf("%s %s failed: %s", nm, coll, conditionMessage(e))); NULL })
    if (is.null(r)) next
    r <- as.data.table(r, keep.rownames = "term_id"); setnames(r, c("TERM", "Description"), c("term", "term"), skip_absent = TRUE)
    parts <- if (coll == "GO") split(r, r$ONTOLOGY) else list(KEGG = r)
    for (o in names(parts)) {
      key <- if (coll == "GO") paste0("GO_", o) else "KEGG"; d <- parts[[o]][order(P.DE, FDR)]
      fwrite(d, file.path(OUT_TAB, sprintf("enrichment_%s_%s.csv", nm, key))); res[[paste(nm, key)]] <- d
      summ[[paste(nm, key)]] <- data.table(set = nm, collection = key, n_cpgs = length(s$cpgs), n_genes_mapped = n_genes, n_terms = nrow(d),
        n_p05 = sum(d$P.DE < 0.05), n_fdr05 = sum(d$FDR < 0.05), top_term = d$term[1], top_P = signif(d$P.DE[1], 3), top_FDR = signif(min(d$FDR), 3))
      logmsg(sprintf("%s %s: %d terms, %d at P<0.05, %d at FDR<0.05 (top: %s)", nm, key, nrow(d), sum(d$P.DE < 0.05), sum(d$FDR < 0.05), d$term[1]))
    }
  }
}
summ <- rbindlist(summ); fwrite(summ, file.path(OUT_TAB, "enrichment_diagnostic_sets_summary.csv"))

## ---- composite figures: one row per set, two boxes per row, every box the same size ---------------------------
FONT <- "Arial"; TOPN <- 5; INK <- "#262626"; SIG <- "#B03A2E"; NS <- "#9AA0A6"
panel <- function(nm, key, tag) {
  d <- res[[paste(nm, key)]]; d <- if (is.null(d)) NULL else head(d[order(P.DE)], TOPN)
  if (is.null(d) || nrow(d) == 0) d <- data.table(term = "no result", P.DE = 1, DE = 0, FDR = 1)
  d[, term := str_trunc(term, 44)]; d[, term := factor(make.unique(term), levels = rev(make.unique(term)))]
  d[, sig := FDR < 0.05]
  ggplot(d, aes(x = -log10(P.DE), y = term, size = DE, fill = sig, colour = sig)) + geom_point(shape = 21, alpha = 0.9) +
    scale_fill_manual(values = c(`TRUE` = SIG, `FALSE` = NS), guide = "none") + scale_colour_manual(values = c(`TRUE` = SIG, `FALSE` = NS), guide = "none") +
    scale_size_continuous(range = c(1.2, 4), limits = c(1, NA), breaks = function(l) unique(round(pretty(l, 3))), name = "genes") +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.05, 0.25))) +
    labs(x = expression(-log[10]~italic(P)), y = NULL, tag = tag) + theme_bw(base_size = 7, base_family = FONT) +
    theme(panel.grid.minor = element_blank(), panel.border = element_rect(colour = INK, linewidth = 0.4), axis.text = element_text(colour = INK, size = 6),
          axis.title = element_text(size = 6.5), plot.tag = element_text(face = "bold", size = 9, family = FONT), legend.position = "none")
}
row_label <- function(nm) ggplot() + annotate("text", x = 0, y = 0.5, label = str_wrap(sets[[nm]]$label, 16), hjust = 0, vjust = 0.5, size = 2.5, family = FONT, fontface = "bold", colour = INK, lineheight = 0.9) +
  annotate("text", x = 0, y = 0.12, label = sets[[nm]]$n_label, hjust = 0, size = 2.2, family = FONT, colour = "#555555") + xlim(0, 1) + ylim(0, 1) + theme_void()
composite <- function(keys, titles, file) {
  tags <- letters[seq_len(length(sets) * 2)]; pl <- list(); i <- 0
  for (nm in names(sets)) { pl[[length(pl) + 1]] <- row_label(nm)
    for (k in keys) { i <- i + 1; pl[[length(pl) + 1]] <- panel(nm, k, tags[i]) } }
  hdr <- lapply(c("", titles), function(t) ggplot() + annotate("text", x = 0.5, y = 0.5, label = t, size = 3, family = FONT, fontface = "bold", colour = INK) + xlim(0, 1) + ylim(0, 1) + theme_void())
  g <- wrap_plots(c(hdr, pl), ncol = 3, widths = c(0.16, 0.42, 0.42), heights = c(0.3, rep(1, length(sets))))
  ggsave(file.path(OUT_FIG, file), g, width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
}
composite(c("GO_BP", "KEGG"), c("GO biological process", "KEGG pathway"), "Enrichment_diagnostic_sets_GO_BP_KEGG.png")
composite(c("GO_MF", "GO_CC"), c("GO molecular function", "GO cellular component"), "Enrichment_diagnostic_sets_GO_MF_CC.png")
print(summ[, .(set, collection, n_cpgs, n_genes_mapped, n_p05, n_fdr05, top_term)])
logmsg("DONE")
