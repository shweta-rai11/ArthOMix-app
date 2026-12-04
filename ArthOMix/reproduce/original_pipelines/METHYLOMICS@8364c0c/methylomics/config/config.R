#!/usr/bin/env Rscript
# =============================================================================
# config.R — shared configuration for the GSE42861 methylomics pipeline
# Fresh, self-contained copy: no paths or files are shared with any sibling
# project directory.
# =============================================================================

ROOT <- Sys.getenv("METH_ROOT",
  "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics")

## Shared, cross-stage resources only. Each pipeline stage lives in its own
## scriptNN_<name>/ folder (script + METHODS_<name>.md + local figures/ and
## tables/ subfolders); DIR$fig / DIR$tab are therefore set locally by each
## stage script, not here, so that no stage's outputs get pooled with another
## stage's.
DIR <- list(
  raw   = file.path(ROOT, "data", "raw"),
  proc  = file.path(ROOT, "data", "processed"),
  log   = file.path(ROOT, "logs"),
  godmc = file.path(ROOT, "data", "raw", "godmc")   # user-supplied GoDMC cis-mQTL flat files (script08 input)
)
for (d in DIR) dir.create(d, showWarnings = FALSE, recursive = TRUE)

F <- list(
  series_gz          = file.path(DIR$raw,  "GSE42861_series_matrix.txt.gz"),
  anno_full_rds      = file.path(DIR$proc, "anno450k_full.rds"),
  beta_rds           = file.path(DIR$proc, "beta_raw.rds"),
  pheno_rds          = file.path(DIR$proc, "pheno.rds"),
  anno_rds           = file.path(DIR$proc, "anno450k.rds"),
  pheno_celltype_rds = file.path(DIR$proc, "pheno_celltype.rds"),   # script02 output -> script03 input
  dmp_rds            = file.path(DIR$proc, "dmp_sexstratified.rds"),     # script03 output
  dmp_sva_rds        = file.path(DIR$proc, "dmp_sva_sexstratified.rds"), # script03_dmp_sva output
  resid_female_rds   = file.path(DIR$proc, "resid_female_sva.rds"),      # script03_dmp_sva output -> WGCNA input
  resid_male_rds     = file.path(DIR$proc, "resid_male_sva.rds"),        # script03_dmp_sva output -> WGCNA input
  dmr_rds            = file.path(DIR$proc, "dmr_sexstratified.rds"),     # script04 output
  wgcna_rds          = file.path(DIR$proc, "wgcna_sexstratified.rds"),   # script05 output
  cpg_pos_rds        = file.path(DIR$proc, "cpg_positions_450k.rds"),    # script08 output: CHR/MAPINFO/gene for all 450K probes
  mr_instruments_rds = file.path(DIR$proc, "mr_instruments_raw.rds"),    # script08 output: pre-harmonisation cis-mQTL instruments
  mr_harmonised_rds  = file.path(DIR$proc, "mr_harmonised.rds"),         # script08 output -> script08b/c input
  mr_outcome_meta_rds = file.path(DIR$proc, "mr_outcome_meta.rds"),      # script08 output: resolved RA GWAS id/ncase/ncontrol -> script08d (coloc) input
  ra_gwas_tsv_gz     = file.path(DIR$raw, "ishigaki_ra_gwas", "GCST90132223_buildGRCh37.tsv.gz")  # Ishigaki et al. 2022 European RA GWAS (GWAS Catalog), script08 outcome input
)

PARAM <- list(
  seed  = 42,
  cores = max(1, parallel::detectCores() - 1)
)

# Fixed canvas for every figure produced across this project. Every png()
# call, single-panel or multi-panel, must use this same size so all figures
# in the thesis chapter are visually consistent. Figures carry no in-plot
# title -- captions are written separately, not rendered on the canvas.
FIG <- list(
  w   = 2400,   # px
  h   = 1800,   # px
  res = 300     # dpi (8in x 6in at 300 dpi)
)

message("config loaded. ROOT = ", ROOT)
