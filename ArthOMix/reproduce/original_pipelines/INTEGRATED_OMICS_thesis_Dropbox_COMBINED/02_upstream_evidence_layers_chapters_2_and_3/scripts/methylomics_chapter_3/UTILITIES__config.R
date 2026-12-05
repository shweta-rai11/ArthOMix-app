#!/usr/bin/env Rscript
# config.R -- shared configuration for the GSE42861 sex-stratified methylomics

ROOT <- Sys.getenv("METH_ROOT", unset = getwd())
if (!file.exists(file.path(ROOT, "UTILITIES", "SCRIPT", "config.R")))
  stop("config.R: '", ROOT, "' is not the repository root. ",
       "Run from the repository root or set METH_ROOT.")

DIR <- list(
  raw   = file.path(ROOT, "data", "raw"),
  proc  = file.path(ROOT, "data", "processed"),
  log   = file.path(ROOT, "results", "logs"),
  godmc = file.path(ROOT, "data", "raw", "godmc")   # user-supplied GoDMC cis-mQTL flat files (08_MENDELIAN_RANDOMISATION input)
)
for (d in DIR) dir.create(d, showWarnings = FALSE, recursive = TRUE)

FS_DIR <- c(lrs     = file.path(ROOT, "09a_FEATURE_SELECTION_LASSO_RF_SVMRFE"),
            lbr     = file.path(ROOT, "09b_FEATURE_SELECTION_LASSO_BORUTA_RFE"),
            celldmc = file.path(ROOT, "09c_FEATURE_SELECTION_CELLDMC"))
fs_folder <- function(file) unname(FS_DIR[ifelse(grepl("celldmc", file), "celldmc", ifelse(grepl("_lbr", file), "lbr", "lrs"))])
fs_tab    <- function(file) file.path(fs_folder(file), "TABLE", file)

F <- list(
  series_gz          = file.path(DIR$raw,  "GSE42861_series_matrix.txt.gz"),
  anno_full_rds      = file.path(DIR$proc, "anno450k_full.rds"),
  beta_rds           = file.path(DIR$proc, "beta_raw.rds"),
  pheno_rds          = file.path(DIR$proc, "pheno.rds"),
  qc_density_rds     = file.path(DIR$proc, "qc_beta_density_curves.rds"),
  anno_rds           = file.path(DIR$proc, "anno450k.rds"),
  pheno_celltype_rds = file.path(DIR$proc, "pheno_celltype.rds"),        # 02_CELLTYPE_DECONVOLUTION output -> 03/04 input
  dmp_rds            = file.path(DIR$proc, "dmp_sexstratified.rds"),     # 03_DIFFERENTIAL_METHYLATION output
  dmp_sva_rds        = file.path(DIR$proc, "dmp_sva_sexstratified.rds"), # 04_DIFFERENTIAL_METHYLATION_SVA output
  resid_female_rds   = file.path(DIR$proc, "resid_female_sva.rds"),      # 04 output -> 06_WGCNA input
  resid_male_rds     = file.path(DIR$proc, "resid_male_sva.rds"),        # 04 output -> 06_WGCNA input
  dmr_rds            = file.path(DIR$proc, "dmr_sexstratified.rds"),     # 05_DIFFERENTIALLY_METHYLATED_REGIONS output
  wgcna_rds          = file.path(DIR$proc, "wgcna_sexstratified.rds"),   # 06_WGCNA output
  cpg_pos_rds        = file.path(DIR$proc, "cpg_positions_450k.rds"),    # 08_MENDELIAN_RANDOMISATION output: CHR/MAPINFO/gene for all 450K probes
  mr_instruments_rds = file.path(DIR$proc, "mr_instruments_raw.rds"),    # 09 output: pre-harmonisation cis-mQTL instruments
  mr_harmonised_rds  = file.path(DIR$proc, "mr_harmonised.rds"),         # 09 output -> 03_mr_female.R / 04_mr_male.R input
  mr_screen_harmonised_rds = file.path(DIR$proc, "mr_screen_harmonised.rds"),
  mr_outcome_meta_rds = file.path(DIR$proc, "mr_outcome_meta.rds"),      # 09 output: resolved RA GWAS id/ncase/ncontrol -> 05_mr_coloc.R input
  ra_gwas_tsv_gz     = file.path(DIR$raw, "ishigaki_ra_gwas", "GCST90132223_buildGRCh37.tsv.gz"),  # Ishigaki et al. 2022 European RA GWAS (GWAS Catalog), MR outcome input
  split_female_rds   = file.path(DIR$proc, "traintest_split_female.rds"),
  split_male_rds     = file.path(DIR$proc, "traintest_split_male.rds")    # male equivalent, same script
)

PARAM <- list(
  seed  = 42,
  cores = max(1, parallel::detectCores() - 1)
)

FIG <- list(
  w   = 3000,   # px
  h   = 2850,   # px
  res = 300     # dpi (10in x 9.5in at 300 dpi)
)

if (capabilities("cairo")) options(bitmapType = "cairo")

train_gsms <- function() {
  if (!file.exists(F$split_female_rds) || !file.exists(F$split_male_rds))
    stop("train/test split not found -- run 02_CELLTYPE_DECONVOLUTION/SCRIPT/02_create_traintest_split.R first")
  sf <- readRDS(F$split_female_rds); sm <- readRDS(F$split_male_rds)
  c(sf$gsm[sf$fold == "train"], sm$gsm[sm$fold == "train"])
}

message("config loaded. ROOT = ", ROOT)
