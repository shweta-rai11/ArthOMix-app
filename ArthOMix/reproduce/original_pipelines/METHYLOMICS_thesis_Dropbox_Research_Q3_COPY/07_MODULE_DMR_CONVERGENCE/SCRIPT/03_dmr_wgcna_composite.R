#!/usr/bin/env Rscript
# 03_dmr_wgcna_composite.R -- ONE figure per sex that puts the DMR result on top of
suppressMessages(library(magick))
ROOT <- Sys.getenv("METH_ROOT", getwd())
source(file.path(ROOT, "UTILITIES", "SCRIPT", "config.R"))       # FIG
OUT_DIR <- file.path(ROOT, "07_MODULE_DMR_CONVERGENCE", "FIGURE")

INK <- "#262626"; FONT <- "Arial"
PX  <- function(pt) pt / 72 * FIG$res                            # pt -> px at the project dpi
TITLE_PX <- PX(11.5); TAG_PX <- PX(13)                           # sizes of 06_WGCNA/SCRIPT/10 (BASE + 2, BASE + 3.5)
X0 <- 61                                                         # left edge of the tags, as in the WGCNA composite
CELL_W <- 900; CELL_H <- 551                                     # DMR cell of row 1
TAB_SCALE <- 0.85
ROW1 <- list(tag_y = 118, y = 170)                               # row 1: tag strip, panels
ROW2 <- list(y = 781)                                            # row 2: table (tag 'd' left of it), legend to its right
BLOCK <- list(y = 1180, h = 1620)
LEG   <- "600x505+2200+145"                                      # legend cell of the WGCNA composite

find1 <- function(dir, pattern) { f <- list.files(dir, pattern, full.names = TRUE); stopifnot(length(f) == 1); f }
blank_tag <- function(im, w = 80, h = 70)                        # the DMR panel files hold their own tag at the top left
  image_composite(im, image_blank(w, h, "white"), offset = "+0+0")

## outermost box borders inside y0..y1: long vertical runs of dark grey
box_gap <- function(fig, y0, y1, min_run) {
  W <- image_info(fig)$width
  g <- matrix(as.integer(image_data(image_convert(fig, colorspace = "gray"), "gray")[1, , ]), nrow = W)
  long <- vapply(seq_len(W), function(x) { r <- rle(g[x, y0:y1] < 170); if (any(r$values)) max(r$lengths[r$values]) else 0L }, 1L) >= min_run
  xs <- which(long); c(left = min(xs) - 1, right = W - max(xs))
}

build <- function(sx, sh1) {
  SX <- toupper(sx)
  dmr <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "FIGURE", paste0("DMR_", sx))
  comp <- image_read(file.path(ROOT, "06_WGCNA", "FIGURE", paste0(SX, "_WGCNA"), paste0(SX, "_WGCNA.png")))
  n <- c(female = 345, male = 138)[[sx]]

  dmr_panel <- function(pat) {
    im <- blank_tag(image_read(find1(dmr, pat))); i <- image_info(im)
    image_resize(im, sprintf("%dx%d", CELL_W, CELL_H), filter = "Lanczos")                          # fit the cell, keep the aspect ratio
  }
  tab <- image_trim(blank_tag(image_read(find1(dmr, "_table[.]png$"))))                             # box only
  tab <- image_resize(tab, sprintf("%d%%", round(100 * TAB_SCALE)), filter = "Lanczos")
  leg <- image_trim(image_crop(comp, LEG))

  fig <- image_blank(FIG$w, FIG$h, "white")
  fig <- image_composite(fig, image_crop(comp, sprintf("%dx%d+0+%d", FIG$w, BLOCK$h, BLOCK$y)), offset = sprintf("+0+%d", BLOCK$y))
  put <- function(fig, im, x, y) image_composite(fig, im, offset = sprintf("+%d+%d", round(x), round(y)))
  tag <- function(fig, s, x, y) image_annotate(fig, s, font = FONT, size = round(TAG_PX), weight = 700, color = "black",
                                               gravity = "northwest", location = sprintf("+%d+%d", round(x), round(y)))
  pan <- list(a = dmr_panel("_a_manhattan[.]png$"), b = dmr_panel("_b_regions_by_direction[.]png$"), c = dmr_panel("_c_region_delta_beta[.]png$"))
  for (k in seq_along(pan)) {
    fig <- put(fig, pan[[k]], X0 + sh1 + (k - 1) * CELL_W, ROW1$y)
    fig <- tag(fig, names(pan)[k], X0 + sh1 + (k - 1) * CELL_W, ROW1$tag_y)
  }
  tw <- image_info(tab)$width; lw <- image_info(leg)$width
  x2 <- (FIG$w - (tw + 60 + lw)) / 2                              # table + legend centred as one group
  fig <- put(fig, tab, x2, ROW2$y); fig <- tag(fig, "d", x2 - 50, ROW2$y - 10)
  fig <- put(fig, leg, x2 + tw + 60, ROW2$y)
  row2_gap <<- c(left = round(x2), right = round(FIG$w - (x2 + tw + 60 + lw)))
  image_annotate(fig, sprintf("Differentially methylated regions and WGCNA modules in the %s stratum (n = %d, training fold)", sx, n),
                 font = FONT, size = round(TITLE_PX), weight = 700, color = INK, gravity = "northwest", location = "+57+40")
}

for (sx in c("female", "male")) {
  sh <- 0
  for (it in 1:4) {                                              # centre row 1 on the page by its outermost box borders
    g1 <- box_gap(build(sx, sh), ROW1$y, ROW1$y + CELL_H, 200)
    if (abs(g1[["right"]] - g1[["left"]]) <= 1) break
    sh <- sh + round((g1[["right"]] - g1[["left"]]) / 2)
  }
  fig <- build(sx, sh)
  g1 <- box_gap(fig, ROW1$y, ROW1$y + CELL_H, 200); g2 <- row2_gap
  message(sprintf("%s: page-to-box gap, row 1 (a-c) left %d / right %d px; row 2 (d + legend) left %d / right %d px", sx, g1[["left"]], g1[["right"]], g2[["left"]], g2[["right"]]))
  out <- file.path(OUT_DIR, sprintf("DMR_WGCNA_%s.png", toupper(sx)))
  image_write(fig, out, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  message("wrote ", out)
}
