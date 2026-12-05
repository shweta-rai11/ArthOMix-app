#!/usr/bin/env Rscript
# 04_diagnostic_sets_top20_figures.R -- one top-20 figure per enrichment category (GO BP, MF, CC, KEGG)
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggplot2); library(patchwork); library(stringr) })
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "11_FUNCTIONAL_ENRICHMENT")
IN_TAB <- file.path(STAGE_DIR, "TABLE", "diagnostic_sets"); OUT_FIG <- file.path(STAGE_DIR, "FIGURE", "top20")
dir.create(OUT_FIG, showWarnings = FALSE, recursive = TRUE)
FONT <- "Arial"; TOPN <- 20; INK <- "#262626"; SIG <- "#B03A2E"; NOM <- "#6B7280"; NS <- "#D1D5DB"; H_PX <- 6000

sets <- data.table(   # figure order, row by row: left = female (or combined), right = male
  set   = c("pool_female", "pool_male", "majority_female", "majority_male", "interaction_female_dominant", "interaction_male_dominant", "interaction_all16", "sv_dmp_combined17"),
  label = c("Module x DMR pool, female (864 CpGs)", "Module x DMR pool, male (733 CpGs)", "Majority-vote panel, female (84 CpGs)", "Majority-vote panel, male (54 CpGs)",
            "Interaction CpGs, female-dominant (9 CpGs)", "Interaction CpGs, male-dominant (7 CpGs)", "Interaction CpGs, combined (16 CpGs)", "SV-adjusted DMP CpGs, combined (17 CpGs)"))
CATS <- c(GO_BP = "GO biological process", GO_MF = "GO molecular function", GO_CC = "GO cellular component", KEGG = "KEGG pathway")

fix_left <- function(p, w = unit(3, "in")) { g <- ggplotGrob(p); i <- which(g$layout$name == "axis-l"); g$widths[g$layout$l[i]] <- w; wrap_elements(full = g) }

lab_w <- function(x, fs) { f <- tempfile(fileext = ".png"); png(f, width = 600, height = 600, res = 300, type = "cairo"); on.exit({ dev.off(); unlink(f) })
  max(vapply(x, function(l) grid::convertWidth(grid::grobWidth(grid::textGrob(l, gp = grid::gpar(fontsize = fs, fontfamily = FONT))), "in", valueOnly = TRUE), 0)) }
AX_SEX <- 7

top_all <- list()
for (key in names(CATS)) {
  d <- rbindlist(lapply(sets$set, function(s) { x <- fread(file.path(IN_TAB, sprintf("enrichment_%s_%s.csv", s, key)))[DE > 0][order(P.DE, -DE)][seq_len(TOPN)][!is.na(term)]
    x[, `:=`(set = s, category = key, rank = seq_len(.N))] }), fill = TRUE)
  top_all[[key]] <- d[, .(category, set, rank, term_id, term, N, DE, P.DE, FDR)]
  gmax <- max(d$DE, na.rm = TRUE)   # one size scale per figure so dot sizes compare across boxes
  panel <- function(s, tag, ax = 6, ttl = 7.5, wrap = 62) {
    x <- copy(d[set == s]); x[, term := if (is.null(wrap)) term else str_wrap(term, wrap)]; x[, term := factor(make.unique(term), levels = rev(make.unique(term)))]; x[, sig := factor(fifelse(FDR < 0.05, "FDR", fifelse(P.DE < 0.05, "nominal", "ns")), levels = c("FDR", "nominal", "ns"))]
    slots <- c(rev(levels(x$term)), strrep(" ", seq_len(TOPN - nrow(x))))   # fixed 20 slots; unused ones are blank and sit at the bottom
    ggplot(x, aes(x = -log10(P.DE), y = term, size = DE, fill = sig, colour = sig)) + geom_point(shape = 21, alpha = 0.9) +
      scale_fill_manual(values = c(FDR = SIG, nominal = NOM, ns = NS), guide = "none") + scale_colour_manual(values = c(FDR = SIG, nominal = NOM, ns = NS), guide = "none") +
      scale_y_discrete(limits = rev(slots), drop = FALSE) +
      scale_size_continuous(range = c(1, 3.6), limits = c(1, gmax), guide = "none") +
      scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.03, 0.12))) +
      labs(x = expression(-log[10]~italic(P)), y = NULL, tag = tag, subtitle = sets[set == s, label]) + theme_bw(base_size = 7, base_family = FONT) +
      theme(panel.grid.minor = element_blank(), panel.border = element_rect(colour = INK, linewidth = 0.4), axis.text = element_text(colour = INK, size = ax),
            axis.title = element_text(size = ax + 1), plot.subtitle = element_text(face = "bold", size = ttl, colour = INK, margin = margin(b = 3)),
            plot.tag = element_text(face = "bold", size = 10, family = FONT), plot.tag.position = c(0, 1))
  }
  g <- wrap_plots(Map(panel, sets$set, letters[seq_len(nrow(sets))]), ncol = 2)
  ggsave(file.path(OUT_FIG, sprintf("Enrichment_top20_%s.png", key)), g, width = FIG$w / FIG$res, height = H_PX / FIG$res, dpi = FIG$res, bg = "white")
  sex_sets <- c(sprintf("%s_female", c("pool", "majority")), "interaction_female_dominant", sprintf("%s_male", c("pool", "majority")), "interaction_male_dominant")
  lab_in <- lab_w(d[set %in% sex_sets, term], AX_SEX) + 0.2   # + tick length and margin; one width for both sexes so the boxes coincide
  for (sx in c("female", "male")) {   # sex-specific files: same three boxes in the same order for both sexes
    ss <- c(sprintf("pool_%s", sx), sprintf("majority_%s", sx), sprintf("interaction_%s_dominant", sx))
    gs <- wrap_plots(Map(function(s, tg) fix_left(panel(s, tg, ax = AX_SEX, ttl = 8.5, wrap = NULL), w = unit(lab_in, "in")), ss, letters[seq_along(ss)]), ncol = 1)
    ggsave(file.path(OUT_FIG, sprintf("Enrichment_top20_%s_%s.png", key, sx)), gs, width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res, bg = "white")
  }
  logmsg(sprintf("%s: figure written (%d FDR<0.05, %d nominal-only, %d P>=0.05 among the plotted)", CATS[[key]], sum(d$FDR < 0.05), sum(d$FDR >= 0.05 & d$P.DE < 0.05), sum(d$P.DE >= 0.05)))
}
fwrite(rbindlist(top_all), file.path(IN_TAB, "top20_terms_all_sets.csv"))
logmsg("DONE")
