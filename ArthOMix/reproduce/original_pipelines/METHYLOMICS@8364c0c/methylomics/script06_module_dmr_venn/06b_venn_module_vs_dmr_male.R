#!/usr/bin/env Rscript
# =============================================================================
# 06g_top_module_vs_dmr_male.R — male equivalent of 06e/06f: identify the
# single most significant male WGCNA module (post-hoc-consolidated network),
# then build a proper two-CpG-set Venn against "falls inside a significant
# male DMR" (dmr_fdr < 0.05, script04_dmr_sexstratified), following the same
# methodology as the female black-module analysis.
#
# Run after script04_dmr_sexstratified/04_dmr_sexstratified.R and
# script05_wgcna_sexstratified/05_wgcna_sexstratified.R (Section 3c).
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({ library(data.table); library(ChAMPdata); library(VennDiagram) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "script06_module_dmr_venn")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")

## ---- 1. identify the single most significant male module ---------------------
mt  <- fread(file.path(ROOT, "script05_wgcna_sexstratified", "tables", "module_trait_male_merged10.csv"))
mod <- fread(file.path(ROOT, "script05_wgcna_sexstratified", "tables", "module_assignment_male_merged10.csv"))
top_module <- mt[module != "grey"][order(fdr_RA)][1]
log(sprintf("most significant male module: %s (%d CpGs, r=%.3f, FDR=%.3g)",
            top_module$module, top_module$n_cpgs, top_module$cor_RA, top_module$fdr_RA))
top_set <- mod[module == top_module$module, cpg]
stopifnot(length(top_set) == top_module$n_cpgs)

## ---- 2. significant male DMRs -------------------------------------------------
dmr <- fread(file.path(ROOT, "script04_dmr_sexstratified", "tables", "dmr_male_full.csv"))
dmr_sig <- dmr[dmr_fdr < 0.05]
log(sprintf("male significant DMRs (dmr_fdr<0.05): %d / %d tested", nrow(dmr_sig), nrow(dmr)))
setnames(dmr_sig, "seqnames", "chr")
setkey(dmr_sig, chr, start, end)

## ---- 3. module-side overlap (which top_set CpGs fall inside a sig DMR) -------
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- get("probe.features")
pos <- data.table(cpg = rownames(pf), chr = paste0("chr", pf$CHR), pos = as.integer(pf$MAPINFO), gene = pf$gene)
top_pos <- merge(data.table(cpg = top_set), pos, by = "cpg")
top_pos <- top_pos[!is.na(pos) & !is.na(chr) & chr != "chrNA"]
top_pos[, `:=`(start = pos, end = pos)]
setkey(top_pos, chr, start, end)

ov_module <- foverlaps(top_pos, dmr_sig, by.x = c("chr", "start", "end"), by.y = c("chr", "start", "end"), nomatch = NULL)
n_module_cpg_in_dmr <- uniqueN(ov_module$cpg)
n_dmr_hit <- ov_module[, .N, by = .(chr, dmr_start = start, dmr_end = end)][, .N]
log(sprintf("%s module CpGs overlapping >=1 significant DMR: %d / %d", top_module$module, n_module_cpg_in_dmr, length(top_set)))
log(sprintf("distinct significant DMRs containing >=1 %s-module CpG: %d / %d", top_module$module, n_dmr_hit, nrow(dmr_sig)))

out <- ov_module[, .(cpg, gene, module_pos = pos, dmr_chr = chr, dmr_start = start, dmr_end = end,
                      dmr_gene = overlapping.genes, dmr_fdr, meandiff, no.cpgs)]
setorder(out, dmr_fdr)
fwrite(out, file.path(DIR$tab, sprintf("%s_module_x_male_significant_dmr.csv", top_module$module)))
log(sprintf("saved module-side overlap table: %d rows", nrow(out)))
print(out[1:min(10, nrow(out))])

## ---- 4. array-wide DMR-CpG set (for a proper two-set Venn) --------------------
allpos <- pos[!is.na(pos) & !is.na(chr) & chr != "chrNA"]
allpos[, `:=`(start = pos, end = pos)]
setkey(allpos, chr, start, end)
ov_all <- foverlaps(allpos, dmr_sig, by.x = c("chr", "start", "end"), by.y = c("chr", "start", "end"), nomatch = NULL)
dmr_set <- unique(ov_all$cpg)
log(sprintf("array-wide CpGs falling inside a significant male DMR: %d (of %d array CpGs with resolved position)",
            length(dmr_set), nrow(allpos)))

common <- intersect(top_set, dmr_set)
stopifnot(length(common) == n_module_cpg_in_dmr)

# scaled = FALSE, ext.text = FALSE: with scaled = TRUE the overlap slice
# (557/9776, a thin sliver relative to the two similarly-sized circles) was
# too narrow to hold its own count, so VennDiagram fell back to an external
# leader-line callout floating above the diagram -- not acceptable for a
# thesis figure. Schematic (non-proportional, equal-circle) rendering with
# leader lines disabled guarantees every count renders inside its own
# region, consistent with the other Venn diagrams in this chapter (e.g.
# venn_female_dmp_vs_modules.png, venn_female_dmp_vs_black.png).
venn_path <- file.path(DIR$fig, sprintf("venn_male_%s_module_vs_dmr.png", top_module$module))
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

fwrite(data.table(cpg = common), file.path(DIR$tab, sprintf("%s_module_x_dmr_common_probes_male.csv", top_module$module)))
log("DONE.")
