# panel_cut.R -- cut the panels of a finished merged figure out of its image, one
slug <- function(x) gsub("^_|_$", "", gsub("[^a-z0-9]+", "_", tolower(x)))

ink_runs <- function(has_ink, min_gap) {                                       # start/end of runs of TRUE, runs closer than min_gap merged
  idx <- which(has_ink); brk <- which(diff(idx) > min_gap)
  data.frame(start = idx[c(1, brk + 1)], end = idx[c(brk, length(idx))])
}
longest_run <- function(v) { e <- rle(v); if (any(e$values)) max(e$lengths[e$values]) else 0L }

cut_panels <- function(img, design, files, dir, pad = 8, min_gap = 20, title = TRUE, bare = character(0)) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  rows  <- strsplit(design, "\n", fixed = TRUE)[[1]]
  cells <- lapply(rows, function(r) { ch <- strsplit(r, "")[[1]]; unique(ch[ch != "#"]) })   # panel letters of each row, left to right
  stopifnot(setequal(unlist(cells), names(files)))
  W <- image_info(img)$width
  g <- matrix(as.integer(image_data(image_convert(img, colorspace = "gray"), "gray")[1, , ]), nrow = W)   # g[x, y]: grey level
  bands <- ink_runs(colSums(g < 250) > 0, min_gap)                                      # row bands
  if (title) bands <- bands[-1, , drop = FALSE]                                # the first band is the title
  stopifnot("row bands do not match the design rows" = nrow(bands) == length(rows))
  cuts <- list()
  for (r in seq_along(rows)) {
    ys <- bands$start[r]:bands$end[r]
    ink_x <- range(which(rowSums(g[, ys, drop = FALSE] < 250) > 0))
    if (length(cells[[r]]) == 1 && cells[[r]] %in% bare) {                        # a box without header strip: the whole row is the box
      strips <- data.frame(start = ink_x[1], end = ink_x[2])
    } else {
      y_top <- ys[which(vapply(ys, function(y) longest_run(g[, y] < 150), 1L) >= 300)[1]]   # top border of the header strips of this row
      fill <- g[, y_top + 4] >= 238 & g[, y_top + 4] <= 242                       # strip fill (grey94), read just inside the border, above the strip text
      stopifnot(any(fill))
      strips <- ink_runs(fill, 5); strips <- strips[strips$end - strips$start >= 300, , drop = FALSE]
      stopifnot("strips do not match the design row" = nrow(strips) == length(cells[[r]]))
    }
    left <- c(ink_x[1], strips$end[-nrow(strips)] + 8); right <- c(left[-1] - 1, ink_x[2])
    for (k in seq_len(nrow(strips)))
      cuts[[cells[[r]][k]]] <- list(geom = sprintf("%dx%d+%d+%d", right[k] - left[k] + 1, length(ys), left[k] - 1, bands$start[r] - 1),
                                    box_w = strips$end[k] - strips$start[k] + 1)
  }
  ims <- lapply(cuts, function(ct) image_border(image_trim(image_crop(img, ct$geom)), "white", sprintf("%dx%d", pad, pad)))
  grp <- vapply(cuts, function(ct) round(ct$box_w / 20), 1)                     # same box width -> same canvas
  out <- character(0)
  for (gid in unique(grp)) {
    m <- names(cuts)[grp == gid]
    w <- max(vapply(ims[m], function(i) image_info(i)$width, 1L)); h <- max(vapply(ims[m], function(i) image_info(i)$height, 1L))
    for (k in m) {
      p <- file.path(dir, paste0(files[[k]], ".png"))
      image_write(image_extent(ims[[k]], sprintf("%dx%d", w, h), gravity = "northwest", color = "white"), p, format = "png", density = sprintf("%dx%d", FIG$res, FIG$res))
      out[k] <- p
    }
  }
  invisible(out[names(files)])
}
