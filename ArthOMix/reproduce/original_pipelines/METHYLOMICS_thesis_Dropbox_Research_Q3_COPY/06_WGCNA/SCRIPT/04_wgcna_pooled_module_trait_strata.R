#!/usr/bin/env Rscript
# 04_wgcna_pooled_module_trait_strata.R -- module-trait association of the
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(WGCNA); library(data.table); library(ggplot2) })
options(stringsAsFactors = FALSE)
STAGE_DIR <- file.path(ROOT, "06_WGCNA")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
say <- function(...) cat(sprintf(...), "\n", sep = "")

wf <- file.path(DIR$proc, "wgcna_pooled_results.rds")
if (!file.exists(wf)) stop("Missing ", wf, " - run 06_WGCNA/SCRIPT/03_wgcna_pooled_network.R first.")
w        <- readRDS(wf)
MEs      <- w$MEs
meta     <- w$meta
sizes    <- table(w$moduleColors)
dis_mods <- w$disease_modules
stopifnot(identical(rownames(MEs), meta$gsm))
say("loaded wgcna_pooled_results.rds : %d modules x %d samples", ncol(MEs), nrow(MEs))
say("disease modules (from 03): %s", paste(dis_mods, collapse = " + "))
say("selection rule           : |cor(ME,RA)| >= %.2f & p < %g", w$config$dm_min_abs_cor, w$config$dm_max_p)

# Part A: per-stratum module-trait tables + labeledHeatmap figures
make_stratum <- function(keep, tag, label) {
  me  <- MEs[keep, , drop = FALSE]
  grp <- meta$group[keep]
  n   <- sum(keep)
  if (length(unique(grp)) < 2) { say("  %s: only one group present - skipped", label); return(NULL) }
  trait <- cbind(Control = as.numeric(grp == "Control"), RA = as.numeric(grp == "RA"))
  C <- stats::cor(me, trait, use = "pairwise.complete.obs")
  P <- corPvalueStudent(C, n)
  ord <- order(-C[, "RA"]); C <- C[ord, , drop = FALSE]; P <- P[ord, , drop = FALSE]
  msym <- sub("^ME", "", rownames(C))
  ysym <- ifelse(msym %in% dis_mods, paste0("* ", msym), msym)
  txt <- paste0(signif(C, 2), "\n(", signif(P, 1), ")"); dim(txt) <- dim(C)
  png(file.path(DIR$fig, sprintf("fig_wgcna_module_trait_RAvsControl_%s.png", tag)),
      width = 640 / 120, height = 950 / 120, units = "in", res = 300)
  par(mar = c(4, 10, 4, 3))
  labeledHeatmap(Matrix = C, xLabels = colnames(C), yLabels = rownames(C), ySymbols = ysym, colorLabels = FALSE,
    colors = blueWhiteRed(50), textMatrix = txt, setStdMargins = FALSE, cex.text = 0.8, zlim = c(-1, 1),
    main = sprintf("Module-trait: Control vs RA\n%s (n = %d)   * = disease module", label, n))
  dev.off()
  out <- data.table(module = msym, size = as.integer(sizes[msym]), n_samples = n,
                    cor_Control = round(C[, "Control"], 3), p_Control = signif(P[, "Control"], 3),
                    cor_RA = round(C[, "RA"], 3), p_RA = signif(P[, "RA"], 3),
                    is_disease_module = msym %in% dis_mods)
  fwrite(out, file.path(DIR$tab, sprintf("WGCNA_pooled_module_trait_RAvsControl_%s.csv", tag)))
  say("  %-11s n=%-4d  wrote table + heatmap", label, n)
  out[, stratum := label][]
}
cat("\n--- PART A: module-trait per stratum ---\n")
res <- list(all    = make_stratum(rep(TRUE, nrow(meta)), "all",    "All samples"),
            female = make_stratum(meta$sex == "F",       "female", "Female"),
            male   = make_stratum(meta$sex == "M",       "male",   "Male"))
res <- Filter(Negate(is.null), res)

# Part B: combined selection figure (All / Female / Male side by side)
cat("\n--- PART B: combined disease-module selection figure ---\n")
d <- rbindlist(lapply(res, function(x) x[, .(module, cor = cor_RA, p = p_RA, n = n_samples, stratum)]))
d[, set := sprintf("%s\n(n=%d)", stratum, n)]
lev <- unique(d[order(match(stratum, c("All samples", "Female", "Male")))]$set)
d[, set := factor(set, levels = lev)]
ord <- res$all[order(-cor_RA)]$module
d[, module := factor(module, levels = rev(ord))]
star <- function(p) ifelse(p < 1e-3, "***", ifelse(p < 1e-2, "**", ifelse(p < 5e-2, "*", "")))
d[, lab := sprintf("%.2f%s", cor, star(p))]
d[, selected := as.character(module) %in% dis_mods]
ylab <- setNames(sprintf("%s (%d)", ord, as.integer(sizes[ord])), ord)
g <- ggplot(d, aes(x = set, y = module, fill = cor)) +
  geom_tile(colour = "grey90", linewidth = 0.4) +
  geom_tile(data = d[selected == TRUE], colour = "black", linewidth = 1.1, fill = NA) +
  geom_text(aes(label = lab), size = 3.1) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1), name = "cor\n(RA)") +
  scale_y_discrete(labels = ylab) + scale_x_discrete(position = "top") +
  labs(x = NULL, y = "WGCNA module (size)") + theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold"),
        axis.text.y = element_text(face = ifelse(rev(ord) %in% dis_mods, "bold", "plain")))
ggsave(file.path(DIR$fig, "fig_module_trait_disease_selection.png"), g, width = 7.2, height = 6.4, dpi = 300, bg = "white")
say("wrote fig_module_trait_disease_selection.png")
fwrite(rbindlist(res), file.path(DIR$tab, "WGCNA_pooled_module_trait_RAvsControl_ALLSTRATA.csv"))
cat("\n=== SUMMARY: cor(ME, RA) for the disease modules, per stratum ===\n")
print(dcast(d[selected == TRUE], module ~ set, value.var = "lab"))
cat("\nDONE\n")
