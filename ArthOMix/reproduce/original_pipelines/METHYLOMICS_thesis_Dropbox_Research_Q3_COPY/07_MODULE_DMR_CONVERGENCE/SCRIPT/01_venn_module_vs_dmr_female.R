#!/usr/bin/env Rscript
# 01_venn_module_vs_dmr_female.R — identify the single most significant
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ChAMPdata); library(VennDiagram) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "07_MODULE_DMR_CONVERGENCE")
DIR$fig <- file.path(STAGE_DIR, "FIGURE")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

## ---- 1. identify the single most significant female module -------------------
mt  <- fread(file.path(ROOT, "06_WGCNA", "TABLE", "module_trait_female_merged10.csv"))
mod <- fread(file.path(ROOT, "06_WGCNA", "TABLE", "module_assignment_female_merged10.csv"))
top_module <- mt[module != "grey"][order(fdr_RA)][1]
log(sprintf("most significant female module: %s (%d CpGs, r=%.3f, FDR=%.3g)",
            top_module$module, top_module$n_cpgs, top_module$cor_RA, top_module$fdr_RA))
top_set <- mod[module == top_module$module, cpg]
stopifnot(length(top_set) == top_module$n_cpgs)

## ---- 2. all array CpGs falling inside a significant female DMR ---------------
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
allpos <- data.table(cpg = rownames(pf), chr = paste0("chr", pf$CHR), pos = as.integer(pf$MAPINFO))
allpos <- allpos[!is.na(pos) & !is.na(chr) & chr != "chrNA"]
allpos[, `:=`(start = pos, end = pos)]
setkey(allpos, chr, start, end)

dmr <- fread(file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE", "dmr_female_full.csv"))
dmr_sig <- dmr[dmr_fdr < 0.05]
log(sprintf("female significant DMRs (dmr_fdr<0.05): %d / %d tested", nrow(dmr_sig), nrow(dmr)))
setnames(dmr_sig, "seqnames", "chr")
setkey(dmr_sig, chr, start, end)

ov_all <- foverlaps(allpos, dmr_sig, by.x = c("chr", "start", "end"), by.y = c("chr", "start", "end"), nomatch = NULL)
dmr_set <- unique(ov_all$cpg)
log(sprintf("array-wide CpGs falling inside a significant female DMR: %d (of %d array CpGs with resolved position)",
            length(dmr_set), nrow(allpos)))

## ---- 3. overlap + Venn ---------------------------------------------------
common <- intersect(top_set, dmr_set)
log(sprintf("intersection (%s module AND inside a significant DMR): %d", top_module$module, length(common)))

venn_path <- file.path(DIR$fig, sprintf("venn_female_%s_module_vs_dmr.png", top_module$module))
png(venn_path, FIG$w, FIG$h, res = FIG$res)
grid::grid.newpage()
draw.pairwise.venn(
  area1 = length(top_set), area2 = length(dmr_set), cross.area = length(common),
  category = c(sprintf("%s module (n=%d)", top_module$module, length(top_set)), sprintf("significant DMR CpGs (n=%d)", length(dmr_set))),
  fill = c("#56B4E9", "#009E73"), alpha = 0.5, cex = 1.6, cat.cex = 1.4,
  cat.pos = c(180, 0), cat.dist = c(0.05, 0.05), scaled = FALSE, ext.text = FALSE, main = ""
)
dev.off()
log(sprintf("saved Venn diagram: %s", venn_path))

fwrite(data.table(cpg = common), file.path(DIR$tab, sprintf("%s_module_x_dmr_common_probes_female.csv", top_module$module)))
log("DONE.")
