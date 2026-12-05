#!/usr/bin/env Rscript
# 05_design_enrichment_figures.R -- GO and KEGG enrichment figures for the eight diagnostic designs
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(missMethyl); library(ggplot2); library(patchwork); library(stringr) })
options(warn = 1)
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")   # not log(): log() is shadowed elsewhere in this repo
STAGE_DIR <- file.path(ROOT, "11_FUNCTIONAL_ENRICHMENT")
OLD_TAB <- file.path(STAGE_DIR, "TABLE", "diagnostic_sets"); OUT_TAB <- file.path(STAGE_DIR, "TABLE", "designs"); OUT_FIG <- file.path(STAGE_DIR, "FIGURE", "designs")
for (d in c(OUT_TAB, OUT_FIG)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
ft <- function(...) file.path(ROOT, ...)
dmp <- readRDS(F$dmp_sva_rds)$female; universe <- if ("cpg" %in% names(dmp)) dmp$cpg else rownames(dmp)
inter <- fread(ft("03_DIFFERENTIAL_METHYLATION", "TABLE", "gene_panel_interaction.csv"))

votes <- function(f, n) fread(fs_tab(f))[n_votes >= n, cpg]
sets <- list(
  p1_female = list(cpgs = votes("ensemble_votes_female_moduledmr.csv", 2), old = "majority_female"),
  p1_male   = list(cpgs = votes("ensemble_votes_male_moduledmr.csv", 2),   old = "majority_male"),
  p2_female = list(cpgs = votes("ensemble_votes_female.csv", 2)),
  p2_male   = list(cpgs = votes("ensemble_votes_male.csv", 2)),
  p3_all16  = list(cpgs = inter$cpg, old = "interaction_all16"),
  p4_dmr29  = list(cpgs = { d <- fread(ft("05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", "dmrff_combined_significant.csv")); unlist(strsplit(d$cpgs, ";")) }),
  p5_female = list(cpgs = inter[dominant_sex == "F", cpg], old = "interaction_female_dominant"),
  p5_male   = list(cpgs = inter[dominant_sex == "M", cpg], old = "interaction_male_dominant"),
  p6_female = list(cpgs = fread(ft("04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "gene_panel_female.csv"))$cpg),
  p7_sv17   = list(cpgs = fread(ft("04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "DMP_COMBINED_SVA.csv"))$probe_id, old = "sv_dmp_combined17"),
  p8_female = list(cpgs = votes("ensemble_votes_female_celldmc.csv", 3)),
  p8_male   = list(cpgs = votes("ensemble_votes_male_celldmc.csv", 3)))
for (k in names(sets)) { sets[[k]]$cpgs <- unique(sets[[k]]$cpgs); stopifnot(all(sets[[k]]$cpgs %in% universe)); logmsg(sprintf("%s: %d CpGs", k, length(sets[[k]]$cpgs))) }
old_sum <- fread(file.path(OLD_TAB, "enrichment_diagnostic_sets_summary.csv"))
for (k in names(sets)) if (!is.null(sets[[k]]$old)) stopifnot(old_sum[set == sets[[k]]$old, unique(n_cpgs)] == length(sets[[k]]$cpgs))   # same CpG count as when script 03 ran

## design x sex -> set key (NA = no model in that sex)
DESIGNS <- data.table(
  design = paste0("p", 1:8),
  name   = c("module_x_DMR", "MR", "interaction16", "DMR_CpGs", "interaction_by_sex", "SV_DMP_female", "SV_DMP_combined", "CellDMC"),
  title  = c("Module x DMR pool, majority-vote panel", "Mendelian randomisation, majority-vote panel", "Sex x RA interaction CpGs",
             "CpGs of the combined-model DMRs", "Interaction CpGs by dominant sex", "SV-adjusted DMP CpGs",
             "SV-adjusted DMP CpGs of the combined model", "CellDMC cell-type-specific panel"),
  female = c("p1_female", "p2_female", "p3_all16", "p4_dmr29", "p5_female", "p6_female", "p7_sv17", "p8_female"),
  male   = c("p1_male", "p2_male", "p3_all16", "p4_dmr29", "p5_male", NA, "p7_sv17", "p8_male"),
  male_note = c(NA, NA, "same 16 CpGs as in females", "same 29 CpGs as in females", NA, "no model: no FDR-significant CpG in males", "same 17 CpGs as in females", NA))
KEYS <- c(GO_BP = "GO biological process", GO_MF = "GO molecular function", GO_CC = "GO cellular component", KEGG = "KEGG pathway")

res <- list(); summ <- list()
for (k in names(sets)) {
  cpgs <- sets[[k]]$cpgs; old <- sets[[k]]$old
  n_genes <- tryCatch(length(unique(unlist(getMappedEntrezIDs(sig.cpg = cpgs, all.cpg = universe, array.type = "450K")$sig.eg))), error = function(e) NA_integer_)
  src <- function(key) { f <- file.path(OUT_TAB, sprintf("enrichment_%s_%s.csv", k, key)); if (file.exists(f)) return(f)
    if (!is.null(old)) { g <- file.path(OLD_TAB, sprintf("enrichment_%s_%s.csv", old, key)); if (file.exists(g)) return(g) }; NULL }
  if (any(vapply(names(KEYS), function(key) is.null(src(key)), TRUE))) {
    for (coll in c("GO", "KEGG")) {
      r <- suppressMessages(gometh(sig.cpg = cpgs, all.cpg = universe, collection = coll, array.type = "450K", plot.bias = FALSE, prior.prob = TRUE))
      r <- as.data.table(r, keep.rownames = "term_id"); setnames(r, c("TERM", "Description"), c("term", "term"), skip_absent = TRUE)
      parts <- if (coll == "GO") split(r, r$ONTOLOGY) else list(KEGG = r)
      for (o in names(parts)) { key <- if (coll == "GO") paste0("GO_", o) else "KEGG"
        fwrite(parts[[o]][order(P.DE, FDR)], file.path(OUT_TAB, sprintf("enrichment_%s_%s.csv", k, key))) }
    }
  }
  for (key in names(KEYS)) { d <- fread(src(key)); res[[paste(k, key)]] <- d
    summ[[paste(k, key)]] <- data.table(set = k, collection = key, n_cpgs = length(cpgs), n_genes_mapped = n_genes, n_terms = nrow(d), n_p05 = sum(d$P.DE < 0.05),
      n_fdr05 = sum(d$FDR < 0.05), top_term = d$term[which.min(d$P.DE)], top_P = signif(min(d$P.DE), 3), top_FDR = signif(min(d$FDR), 3)) }
  logmsg(sprintf("%s: enrichment ready (%d genes mapped)", k, n_genes))
}
summ <- rbindlist(summ); fwrite(summ, file.path(OUT_TAB, "design_enrichment_summary.csv"))

FONT <- "Arial"; TOPN <- 5; INK <- "#262626"; WRAP <- 72; H_PX <- 5000; LO <- "#B2182B"; HI <- "#2166AC"; PMAX <- 0.05
CATL <- c(GO_BP = "GO:BP", GO_MF = "GO:MF", GO_CC = "GO:CC", KEGG = "KEGG")
top_of <- function(k) { if (is.na(k)) return(NULL); ng <- summ[set == k, unique(n_genes_mapped)]
  rbindlist(lapply(names(CATL), function(key) { x <- res[[paste(k, key)]][DE > 0][order(P.DE, -DE, term)][seq_len(TOPN)][!is.na(term)]
    x[, `:=`(cat = factor(CATL[[key]], levels = CATL), ratio = DE / ng, sig = FDR < 0.05, term = str_wrap(term, WRAP))] }), fill = TRUE) }
dots <- function(x, ttl, tag, note = NULL, dmax) {
  if (is.null(x)) {
    x <- data.table(cat = factor(rep(CATL, each = TOPN), levels = CATL), term = strrep(" ", seq_len(TOPN * 4)), ratio = NA_real_, DE = NA_real_, P.DE = NA_real_, sig = FALSE)
    lab <- data.table(cat = factor(CATL[2], levels = CATL), term = strrep(" ", TOPN + 3), ratio = 0.5, txt = str_wrap(note, 44))
  } else lab <- NULL
  x <- copy(x); x[, term := make.unique(as.character(term))]; x[, term := factor(term, levels = rev(unique(term)))]
  p <- ggplot(x, aes(x = ratio, y = term)) + guides(size = guide_legend(override.aes = list(fill = "grey60", colour = "transparent")), fill = guide_colourbar(barwidth = 9, barheight = 1.2)) +
    geom_point(aes(size = DE, fill = P.DE, colour = sig), shape = 21, stroke = 1.1, na.rm = TRUE) +
    facet_grid(cat ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient(low = LO, high = HI, limits = c(0, PMAX), oob = scales::squish, name = "P (raw)", breaks = c(0, 0.025, 0.05), labels = c("0", "0.025", "≥ 0.05")) +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "transparent"), guide = "none") +
    scale_size_continuous(name = "Count", range = c(3.5, 9), limits = c(1, dmax), breaks = function(l) unique(round(pretty(l, 3)))) +
    scale_x_continuous(limits = if (is.null(note)) NULL else c(0, 1), expand = expansion(mult = c(0.12, 0.12))) +
    labs(x = "Gene ratio", y = NULL, title = ttl, tag = tag) + theme_bw(base_size = 11, base_family = FONT) +
    theme(axis.text.y = element_text(size = 10, colour = INK, lineheight = 0.85), axis.text.x = element_text(size = 10, colour = INK), axis.title.x = element_text(size = 11.5),
          strip.text.y = element_text(angle = 0, face = "bold", size = 11), panel.grid.minor = element_blank(), panel.border = element_rect(colour = INK, linewidth = 0.4),
          plot.title = element_text(size = 11.5, face = "bold", colour = INK, lineheight = 0.95, margin = margin(l = 26, b = 4)), plot.title.position = "plot",
          plot.tag = element_text(face = "bold", size = 16, family = FONT), plot.tag.position = c(0, 1), legend.title = element_text(size = 10.5), legend.text = element_text(size = 10),
          legend.position = "bottom", legend.box = "horizontal")
  if (!is.null(lab)) p <- p + geom_text(data = lab, aes(x = ratio, y = term, label = txt), inherit.aes = FALSE, size = 3.6, family = FONT, colour = INK, lineheight = 0.95) +
      theme(axis.text.x = element_text(colour = "transparent"), axis.title.x = element_text(colour = "transparent"), axis.ticks = element_line(colour = "transparent"), panel.grid = element_blank())
  p
}
n_lab <- function(k) sprintf("%d CpGs, %d genes", summ[set == k, unique(n_cpgs)], summ[set == k, unique(n_genes_mapped)])
tops <- list()
for (i in seq_len(nrow(DESIGNS))) {
  D <- DESIGNS[i]; tf <- top_of(D$female); tm <- top_of(D$male); tops[[i]] <- rbindlist(list(if (!is.null(tf)) cbind(tf, sex = "female"), if (!is.null(tm)) cbind(tm, sex = "male")), fill = TRUE)[, design := D$design]
  dmax <- max(1, tf$DE, tm$DE, na.rm = TRUE)
  t_f <- sprintf("%s, female (%s)", D$title, n_lab(D$female))
  t_m <- if (is.na(D$male)) sprintf("%s, male (%s)", D$title, D$male_note) else sprintf("%s, male (%s%s)", D$title, n_lab(D$male), if (is.na(D$male_note)) "" else paste0("; ", D$male_note))
  pa <- dots(tf, t_f, "a", dmax = dmax); pb <- dots(tm, t_m, "b", note = if (is.na(D$male)) "No male model: no FDR-significant CpG in males" else NULL, dmax = dmax)
  nr <- function(x) if (is.null(x)) TOPN * 4 else nrow(x)   # panel heights follow the number of rows, so a row is equally tall in a and b
  g <- (pa / pb) + plot_layout(guides = "collect", heights = c(nr(tf) + 7, nr(tm) + 7)) & theme(legend.position = "bottom")
  ggsave(file.path(OUT_FIG, sprintf("Enrichment_%s_%s.png", D$design, D$name)), g, width = FIG$w / FIG$res, height = H_PX / FIG$res, dpi = FIG$res, bg = "white")
  logmsg(sprintf("%s written", D$design))
}
fwrite(rbindlist(tops, fill = TRUE)[, .(design, sex, cat, term_id, term, N, DE, ratio, P.DE, FDR)], file.path(OUT_TAB, "design_top_terms.csv"))
TOP_TAB <- 100
tab100 <- rbindlist(lapply(seq_len(nrow(DESIGNS)), function(i) { D <- DESIGNS[i]
  rbindlist(lapply(c("female", "male"), function(sx) { k <- D[[sx]]; if (is.na(k)) return(NULL); ng <- summ[set == k, unique(n_genes_mapped)]
    rbindlist(lapply(names(CATL), function(key) { x <- res[[paste(k, key)]][DE > 0][order(P.DE, -DE, term)][seq_len(TOP_TAB)][!is.na(term)]
      x[, .(design = D$design, design_name = D$title, sex = sx, category = CATL[[key]], rank = seq_len(.N), term_id, term, N, DE, gene_ratio = DE / ng, P = P.DE, FDR)] })) })) }))
fwrite(tab100, file.path(OUT_TAB, "design_top100_terms.csv"))
if (requireNamespace("writexl", quietly = TRUE)) writexl::write_xlsx(split(tab100, tab100$design), file.path(OUT_TAB, "design_top100_terms.xlsx"))
logmsg(sprintf("top-100 tables written (%d rows)", nrow(tab100)))
print(dcast(summ[, .(set, collection, n_fdr05)], set ~ collection, value.var = "n_fdr05"))
logmsg("DONE")
