#!/usr/bin/env Rscript
# 05_wgcna_pooled_disease_module_venn.R -- Venn diagrams of the pooled-network
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ggVennDiagram); library(ggplot2) })
options(stringsAsFactors = FALSE)
STAGE_DIR <- file.path(ROOT, "06_WGCNA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
say <- function(...) cat(sprintf(...), "\n", sep = "")

wf <- file.path(DIR$proc, "wgcna_pooled_results.rds")
if (!file.exists(wf)) stop("Missing ", wf, " - run 06_WGCNA/SCRIPT/03_wgcna_pooled_network.R first.")
w        <- readRDS(wf)
ct       <- as.data.table(w$cpg_tab)
mt       <- as.data.table(w$module_trait_table)
dis_mods <- w$disease_modules
disease_cpgs <- w$disease_cpgs
say("disease modules: %s", paste(dis_mods, collapse = " + "))
say("disease-module CpGs: %d", length(disease_cpgs))
for (m in dis_mods)
  say("  %-11s n=%-5d cor(ME,RA)=%+.3f  ->  consistent overlap: %s DMR CpGs",
      m, ct[module == m, .N], mt[module == m, cor_RA], ifelse(mt[module == m, cor_RA] > 0, "HYPER", "HYPO"))

# nudge long two-line set-name labels away from the anchor so they don't cross into the ellipse
fix_label_overlap <- function(p) {
  tryCatch({
    is_setname_layer <- vapply(p$layers, function(l) inherits(l$geom, "GeomText") && "name" %in% names(l$data), logical(1))
    i <- which(is_setname_layer)[1]
    if (!is.na(i)) {
      d <- p$layers[[i]]$data
      d$hjust <- ifelse(d$X <= mean(range(d$X)), 1, 0)
      d$X <- d$X + ifelse(d$hjust == 1, -0.3, 0.3)
      p$layers[[i]]$data <- d
      p$layers[[i]]$mapping <- modifyList(p$layers[[i]]$mapping, aes(hjust = .data$hjust))
    }
    p
  }, error = function(e) p)
}
save_venn <- function(sets, file, title, hi, w = 6.6, h = 5.4, set_size = 3.8, title_size = 10.5) {
  p <- ggVennDiagram(sets, label = "count", label_alpha = 0, edge_size = 0.5, set_size = set_size) +
    scale_fill_gradient(low = "#F7FBFF", high = hi) +
    scale_x_continuous(expand = expansion(mult = 0.28)) +
    scale_y_continuous(expand = expansion(mult = 0.10)) +
    coord_cartesian(clip = "off") + labs(title = title) +
    theme(legend.position = "none", plot.title = element_text(face = "bold", size = title_size),
          plot.margin = margin(8, 22, 8, 22))
  p <- fix_label_overlap(p)
  ggsave(file.path(DIR$fig, file), p, width = w, height = h, dpi = 300, bg = "white")
  say("  wrote %s", file)
}
# fill colour per module: the module's own WGCNA colour (dark = hyper, light = hypo)
lighten <- function(col, f = 0.65) { rgb_vec <- 255 - (255 - col2rgb(col)[, 1]) * (1 - f); rgb(rgb_vec[1], rgb_vec[2], rgb_vec[3], maxColorValue = 255) }
venn_hi <- function(m, dirn) {
  base <- if (m == "yellow") "#F9A825" else if (m == "brown") "#6D4C41" else m
  if (dirn == "hyper") base else lighten(base)
}

# ---- 1. two-set candidate Venn per sex: disease modules n sex DMR CpGs -----
cat("\n===== CANDIDATE VENN (disease modules n sex DMR CpGs) =====\n")
mlab <- sprintf("Disease modules\n(%s)", paste(dis_mods, collapse = " + "))
for (sx in c("Male", "Female")) {
  dset <- w$dmr_sets[[sx]]$cpg
  n_hit <- length(intersect(disease_cpgs, dset))
  save_venn(setNames(list(dset, disease_cpgs), c(paste(sx, "DMR CpGs"), mlab)),
            sprintf("fig_venn_%s_disease_candidates.png", tolower(sx)),
            sprintf("%s: disease modules n %s DMR CpGs = %d", sx, sx, n_hit),
            if (sx == "Female") "#9E9E9E" else "#616161", w = 6.5, h = 5.6, set_size = 3.6, title_size = 11)
}

# ---- 2. directional Venns: each disease module x hyper / hypo DMR CpGs ------
all_rows <- list(); summary_rows <- list()
for (sx in c("Female", "Male")) {
  dset  <- w$dmr_sets[[sx]]
  hyper <- dset[dir == "hyper in RA", cpg]; hypo <- dset[dir == "hypo in RA", cpg]
  cat(sprintf("\n===== %s : %d hyper-in-RA / %d hypo-in-RA DMR CpGs =====\n", sx, length(hyper), length(hypo)))
  dmp <- fread(file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", sprintf("dmp_%s_full.csv", tolower(sx))))[, .(cpg, logFC_M, dbeta, fdr_bacon)]
  for (m in dis_mods) {
    mg      <- ct[module == m, cpg]
    r       <- mt[module == m, cor_RA]
    consist <- if (r > 0) "hyper" else "hypo"
    int_hyper <- intersect(mg, hyper); int_hypo <- intersect(mg, hypo)
    save_venn(setNames(list(mg, hyper), c(sprintf("%s module\n(cor=%+.2f)", m, r), paste0(sx, " DMR_hyper"))),
              sprintf("fig_diseasemod_venn_%s_%s_hyper.png", m, tolower(sx)),
              sprintf("%s | %s module n DMR_hyper = %d%s", sx, m, length(int_hyper), if (consist == "hyper") "   [direction-consistent]" else ""),
              venn_hi(m, "hyper"))
    save_venn(setNames(list(mg, hypo), c(sprintf("%s module\n(cor=%+.2f)", m, r), paste0(sx, " DMR_hypo"))),
              sprintf("fig_diseasemod_venn_%s_%s_hypo.png", m, tolower(sx)),
              sprintf("%s | %s module n DMR_hypo = %d%s", sx, m, length(int_hypo), if (consist == "hypo") "   [direction-consistent]" else ""),
              venn_hi(m, "hypo"))
    ann <- function(cpgs, dirlab) if (!length(cpgs)) NULL else
      data.table(sex = sx, module = m, cor_ME_RA = round(r, 3), direction = dirlab,
                 consistent = (substr(dirlab, 1, 4) == substr(consist, 1, 4)), cpg = cpgs,
                 gene = ct$gene[match(cpgs, ct$cpg)],
                 logFC_M = dmp$logFC_M[match(cpgs, dmp$cpg)], dbeta = dmp$dbeta[match(cpgs, dmp$cpg)],
                 DMP_FDR = dmp$fdr_bacon[match(cpgs, dmp$cpg)], DMR_FDR = dset$dmr_fdr[match(cpgs, dset$cpg)],
                 kME = ct$kME_own[match(cpgs, ct$cpg)], GS_RA = ct$GS_RA[match(cpgs, ct$cpg)])
    all_rows[[paste(sx, m)]] <- rbind(ann(int_hyper, "hyper in RA"), ann(int_hypo, "hypo in RA"), fill = TRUE)
    summary_rows[[paste(sx, m)]] <- data.table(
      sex = sx, module = m, module_size = length(mg), cor_ME_RA = round(r, 3),
      module_direction = ifelse(r > 0, "HYPER in RA", "HYPO in RA"),
      n_overlap_hyper = length(int_hyper), n_overlap_hypo = length(int_hypo),
      n_consistent = if (consist == "hyper") length(int_hyper) else length(int_hypo),
      n_inconsistent = if (consist == "hyper") length(int_hypo) else length(int_hyper))
    say("  %-11s cor=%+.2f | n DMR_hyper=%-5d n DMR_hypo=%-5d  (consistent = %s)", m, r, length(int_hyper), length(int_hypo), consist)
  }
  rows <- rbindlist(all_rows[grep(paste0("^", sx, " "), names(all_rows))], fill = TRUE)
  if (nrow(rows)) fwrite(rows, file.path(DIR$tab, sprintf("WGCNA_pooled_diseasemod_DMR_intersection_%s.csv", tolower(sx))))
}
sm <- rbindlist(summary_rows)
fwrite(sm, file.path(DIR$tab, "WGCNA_pooled_diseasemod_DMR_direction_summary.csv"))
cat("\n===== DIRECTION SUMMARY =====\n"); print(sm)
cat("\nA well-behaved disease module has n_consistent >> n_inconsistent.\nDONE\n")
