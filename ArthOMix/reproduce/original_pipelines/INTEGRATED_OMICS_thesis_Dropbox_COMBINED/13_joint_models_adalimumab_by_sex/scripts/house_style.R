#!/usr/bin/env Rscript
# house_style.R -- shared composite-figure conventions for the MULTIOMICS + Q4
# thesis figures, matching the visual alignment style used throughout
# Research_Q3_METHYLOMICS_sexstratified_COPY (see e.g. that chapter's
# 05_DIFFERENTIALLY_METHYLATED_REGIONS/SCRIPT/13_dmr_composite_MF_figure.R):
# patchwork::wrap_plots() against an explicit grid design string, bold letter
# tags (A, B, C...), a shared theme, then a magick trim+center pass onto a
# fixed white canvas. Methylomics duplicates this block per-script; here it's
# factored into one sourced helper -- same rendered pixels, less repetition.
suppressMessages({
  library(ggplot2); library(patchwork); library(magick); library(ragg); library(systemfonts)
})

FIG       <- list(w = 3000, h = 2850, res = 300)   # 10in x 9.5in @ 300dpi -- methylomics' canvas
MARGIN_PX <- 60
INK       <- "grey15"
FONT      <- if (nrow(systemfonts::match_fonts("Arial")) > 0 &&
                  grepl("arial", basename(systemfonts::match_fonts("Arial")$path), ignore.case = TRUE)) "Arial" else ""
BASE      <- 9.5
TXT       <- (BASE - 1.5) / .pt

th <- theme_bw(base_size = BASE, base_family = FONT) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25, colour = "grey92"),
        panel.border = element_rect(linewidth = 0.45, colour = "grey35"), axis.ticks = element_line(linewidth = 0.3, colour = "grey35"),
        axis.text = element_text(colour = INK, size = BASE - 1), axis.title = element_text(colour = INK, size = BASE),
        strip.background = element_rect(fill = "grey94", colour = "grey35", linewidth = 0.45),
        strip.text = element_text(size = BASE - 1.9, margin = margin(2.5, 1, 2.5, 1)),
        plot.margin = margin(4, 5, 4, 5), plot.tag = element_text(face = "bold", size = BASE + 3.5))

tag <- function(p, l) p + labs(tag = l)
ttl_theme <- theme(plot.title = element_text(family = FONT, size = BASE + 2, face = "bold", colour = INK, margin = margin(0, 0, 3, 0)),
                    plot.margin = margin(2, 2, 2, 2))

log_ts <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

# Render a patchwork figure to a target pixel box and trim to its ink extent.
render_trim <- function(fig, w_px, h_px) {
  f <- tempfile(fileext = ".png")
  ggsave(f, fig, width = w_px / FIG$res, height = h_px / FIG$res, dpi = FIG$res, bg = "white", device = ragg::agg_png)
  image_trim(image_read(f))
}

# Build a lettered composite from a named list of panels + a wrap_plots design
# string, then trim and re-center it on a fixed FIG$w x FIG$h white canvas
# with MARGIN_PX breathing room -- the same "trim, then center on a fixed
# page" alignment principle methylomics uses, simplified to a single pass
# (methylomics' 4-pass width/height search exists only to hit an exact
# points-wide literal table-box layout, which these figures don't have).
assemble_and_save <- function(panels, tags_vec, design, out_path, widths = NULL, heights = NULL, title = TRUE) {
  stopifnot(length(panels) == length(tags_vec))
  panels <- lapply(panels, function(p) p + labs(title = NULL, subtitle = NULL, caption = NULL))
  pn <- Map(tag, panels, tags_vec)
  names(pn) <- LETTERS[seq_along(pn)]
  fig <- wrap_plots(pn, design = design, widths = widths, heights = heights)
  if (title) fig <- fig + plot_annotation(theme = ttl_theme)

  w0 <- FIG$w - 2 * MARGIN_PX; h0 <- FIG$h - 2 * MARGIN_PX
  im <- render_trim(fig, w0, h0)
  ii <- image_info(im)
  off_x <- round((FIG$w - ii$width) / 2)
  off_y <- round((FIG$h - ii$height) / 2)
  out <- image_composite(image_blank(FIG$w, FIG$h, "white"), im, offset = sprintf("+%d+%d", off_x, off_y))
  dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
  image_write(out, out_path, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
  stopifnot(image_info(out)$width == FIG$w, image_info(out)$height == FIG$h)
  log_ts(sprintf("wrote %s: %d x %d px; margins L%d R%d T%d B%d",
                  basename(out_path), FIG$w, FIG$h, off_x, FIG$w - off_x - ii$width, off_y, FIG$h - off_y - ii$height))
  invisible(out_path)
}
