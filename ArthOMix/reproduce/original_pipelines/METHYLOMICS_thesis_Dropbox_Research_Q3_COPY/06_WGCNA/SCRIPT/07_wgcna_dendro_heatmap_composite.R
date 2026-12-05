# 07_wgcna_dendro_heatmap_composite.R -- one dendrogram + one module-trait
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(WGCNA); library(magick) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "06_WGCNA"); DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
tmp <- tempdir()
W_A <- 1500; W_B <- FIG$w - W_A          # panel widths in px; heights = FIG$h

make_figure <- function(sx) {
  ## ---- (a) dendrogram, block 1, two colour rows ------------------------------
  net  <- readRDS(file.path(DIR$proc, sprintf("wgcna_sexstrat_net_%s.rds", sx)))
  inp  <- readRDS(file.path(DIR$proc, sprintf("wgcna_input_%s.rds", sx)))       # 20000 CpGs x samples
  cons <- fread(file.path(DIR$tab, sprintf("module_assignment_%s_merged10.csv", sx)))
  stopifnot(identical(cons$cpg, rownames(inp)))
  bg <- net$blockGenes[[1]]
  n_init <- length(setdiff(unique(net$colors), "grey")); n_cons <- length(setdiff(unique(cons$module), "grey"))
  cols <- cbind(net$colors[bg], cons$module[bg])
  colnames(cols) <- c(sprintf("initial (%d)", n_init), sprintf("merged (%d)", n_cons))
  log(sprintf("%s block 1: %d CpGs; %d initial / %d consolidated non-grey modules across the network",
              sx, length(bg), n_init, n_cons))
  pa <- file.path(tmp, sprintf("panel_a_%s.png", sx))
  png(pa, W_A, FIG$h, res = FIG$res)
  plotDendroAndColors(net$dendrograms[[1]], colors = cols, groupLabels = colnames(cols),
                      dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05,
                      main = "", cex.colorLabels = 0.75, cex.axis = 0.8, cex.lab = 0.9,
                      marAll = c(1, 5, 1.5, 1), ylab = "Height (1 - TOM)")
  dev.off()

  ## ---- (b) module-trait heatmap, this sex only --------------------------------
  mt <- fread(file.path(DIR$tab, sprintf("module_trait_%s_merged10.csv", sx)))[module != "grey"]
  mt <- mt[order(-abs(cor_RA))]
  mt[, sig := !is.na(fdr_RA) & fdr_RA < 0.05]
  mt[, star := sig & seq_len(.N) == 1L]
  ysym <- sprintf("%s%s (%s)", ifelse(mt$star, "* ", ""), mt$module, format(mt$n_cpgs, big.mark = ",", trim = TRUE))
  C <- cbind(Control = -mt$cor_RA, RA = mt$cor_RA); rownames(C) <- seq_len(nrow(C))
  txt <- matrix(sprintf("%.2f (%.0e)", C, cbind(mt$p_RA, mt$p_RA)), ncol = 2)
  pb <- file.path(tmp, sprintf("panel_b_%s.png", sx))
  png(pb, W_B, FIG$h, res = FIG$res)
  par(mar = c(3.5, 11, 4.5, 5))
  labeledHeatmap(Matrix = C, xLabels = colnames(C), yLabels = ysym, colorLabels = FALSE,
                 colors = blueWhiteRed(50), textMatrix = txt, setStdMargins = FALSE, cex.text = 0.6, cex.lab = 0.85,
                 zlim = c(-0.4, 0.4), main = "", naColor = "white")   # |r| <= 0.30 for every module: a +-1 scale renders every cell near-white
  xc <- grconvertX(0.5, from = "ndc", to = "user")     # centre titles on the whole panel, not the narrow plot region
  mtext("Module-eigengene correlation with RA status", side = 3, line = 2.4, at = xc, cex = 0.75)
  mtext("cell: r (p); colour scale -0.4 to 0.4; * top (highest |r|) module at BH-FDR < 0.05", side = 3, line = 1.1, at = xc, cex = 0.6)
  dev.off()

  ## ---- assemble on the FIG canvas ---------------------------------------------
  A <- image_read(pa); B <- image_read(pb)
  A <- image_annotate(A, "a", size = 60, weight = 700, location = "+30+20")
  B <- image_annotate(B, "b", size = 60, weight = 700, location = "+20+20")
  out <- image_append(c(A, B))
  out <- image_extent(out, sprintf("%dx%d", FIG$w, FIG$h), gravity = "west", color = "white")
  path <- file.path(DIR$fig, sprintf("fig_wgcna_dendro_moduletrait_%s.png", sx))
  image_write(out, path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  log(sprintf("wrote %s (%s)", basename(path), paste(image_info(out)[, c("width", "height")], collapse = "x")))
  log(sprintf("%s heatmap: %d modules (%d at FDR<0.05, %d starred [top])", sx, nrow(mt), sum(mt$sig), sum(mt$star)))
}

for (sx in c("female", "male")) make_figure(sx)
