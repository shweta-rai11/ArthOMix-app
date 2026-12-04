#!/usr/bin/env Rscript
# =============================================================================
# 06_venn_module_vs_dmr_female.R — identify the single most significant
# female WGCNA module (post-hoc-consolidated network,
# script05_wgcna_sexstratified/05_wgcna_sexstratified.R Section 3c), then
# build a two-CpG-set Venn against "falls inside a significant female DMR"
# (dmr_fdr < 0.05, script04_dmr_sexstratified).
#
# For a valid Venn diagram both circles must be the same kind of set (CpGs),
# so this script builds the full DMR-side CpG set: every array CpG (any of
# the 485,512 with a resolved CHR/MAPINFO in ChAMPdata::probe.features, not
# restricted to the top module or even to the 20,000-probe WGCNA network)
# whose genomic position falls inside >=1 significant female DMR. This is a
# genuinely different, much larger background than the 20,000-probe WGCNA
# network the module was drawn from -- the two circles are therefore not
# nested subsets of a shared universe, and their "only" regions should be
# read as "not in the other set", not as "inconsistent with it".
#
# See METHODS_feature_selection.md for rationale and results (this section's
# convergent-evidence design follows Wang et al. (2021), Transl Psychiatry).
#
# Run after script04_dmr_sexstratified/04_dmr_sexstratified.R and
# script05_wgcna_sexstratified/05_wgcna_sexstratified.R. Male equivalent:
# 06b_venn_module_vs_dmr_male.R.
# =============================================================================
source(file.path(Sys.getenv("METH_ROOT", "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"), "config", "config.R"))
suppressMessages({ library(data.table); library(ChAMPdata); library(VennDiagram) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "script06_module_dmr_venn")
DIR$fig <- file.path(STAGE_DIR, "figures")
DIR$tab <- file.path(STAGE_DIR, "tables")

## ---- 1. identify the single most significant female module -------------------
mt  <- fread(file.path(ROOT, "script05_wgcna_sexstratified", "tables", "module_trait_female_merged10.csv"))
mod <- fread(file.path(ROOT, "script05_wgcna_sexstratified", "tables", "module_assignment_female_merged10.csv"))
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

dmr <- fread(file.path(ROOT, "script04_dmr_sexstratified", "tables", "dmr_female_full.csv"))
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

# scaled = FALSE, ext.text = FALSE: schematic (non-proportional) style,
# consistent with 06b_venn_module_vs_dmr_male.R. A proportional layout left
# thin overlap slices unable to hold their own count, forcing an external
# leader-line callout in an earlier version of the male script; this setting
# guarantees every count renders inside its own region regardless of how
# thin the true proportional overlap slice would be.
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
