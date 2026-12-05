## The precomputed results bundled with the app must give the numbers reported in the thesis
## (sweta_rai_revision.docx, 1 December 2026). Each expectation quotes the thesis statement it checks.
## Source of every file: reproduce/provenance/provenance.csv.

suppressWarnings(suppressMessages(source_from_app_root("global.R")))

pre <- function(...) file.path(app_dir, "data", "preloaded", ...)
rd <- function(...) as.data.frame(data.table::fread(pre(...), showProgress = FALSE))
truthy <- function(x) toupper(as.character(x)) %in% c("TRUE", "T")

test_that("Chapter 2: sex-stratified DEGs, MR-prioritised genes and the six-gene panels", {
  ## "5,131 differentially expressed genes (DEGs) ... 2,238 upregulated in RA and 2,893 downregulated"
  f <- rd("transcriptomics", "results", "tables", "DEG_female_full.csv")
  expect_equal(sum(truthy(f$sig)), 5131)
  expect_equal(sum(f$dir == "Up in RA"), 2238)
  ## "5,820 DEGs were identified, with 2,510 upregulated and 3,310 downregulated"
  m <- rd("transcriptomics", "results", "tables", "DEG_male_full.csv")
  expect_equal(sum(truthy(m$sig)), 5820)
  expect_equal(sum(m$dir == "Up in RA"), 2510)
  ## "32 female, 25 male MR-prioritised genes"; "2,351 genes"
  expect_equal(nrow(rd("transcriptomics", "results", "tables", "FS_input_female.csv")), 32)
  expect_equal(nrow(rd("transcriptomics", "results", "tables", "FS_input_male.csv")), 25)
  cf <- rd("transcriptomics", "results", "tables", "candidates_female_disease.csv")
  cm <- rd("transcriptomics", "results", "tables", "candidates_male_disease.csv")
  expect_equal(nrow(cf), 2045)
  expect_equal(length(union(cf$gene, cm$gene)), 2351)
  ## "consensus of 6 genes: C6orf136, ESYT1, GNL1, IKZF3, MED1, and SMARCC2" / "ESYT1, HLA-DMA, INPP5B, MED1, SMARCC2, and VPS52"
  ml <- readRDS(pre("transcriptomics", "processed", "new", "ml_features.rds"))
  expect_setequal(ml$female$consensus, c("C6orf136", "ESYT1", "GNL1", "IKZF3", "MED1", "SMARCC2"))
  expect_setequal(ml$male$consensus, c("ESYT1", "HLA-DMA", "INPP5B", "MED1", "SMARCC2", "VPS52"))
})

test_that("Chapter 3: DMPs, dmrff DMRs and WGCNA modules", {
  t3 <- function(...) rd("methylomics", "tables", ...)
  ## "Out of seven CpGs" (female, SVA model); "17 CpGs at FDR < 0.05" (combined model)
  expect_equal(sum(t3("script03_dmp_sva_sexstratified", "tables", "dmp_female_full.csv")$fdr_bacon < 0.05), 7)
  expect_equal(sum(t3("script03_dmp_sva_sexstratified", "tables", "dmp_male_full.csv")$fdr_bacon < 0.05), 0)
  expect_equal(sum(t3("script03_dmp_sva_sexstratified", "tables", "dmp_all_full.csv")$fdr_bacon < 0.05), 17)
  ## "1685 candidate methylation regions, out of which 3 were differentially methylated regions"
  ## "three in females (C16orf75, YTHDC1, CCDC57) and six in males (CHMP6, DSTN, CUX1, GALR1, TMEM50B, CENPN)"
  df <- t3("script04_dmr_sexstratified", "tables", "dmr_female_full.csv")
  dm <- t3("script04_dmr_sexstratified", "tables", "dmr_male_full.csv")
  da <- t3("script04_dmr_sexstratified", "tables", "dmr_all_full.csv")
  expect_equal(c(nrow(df), nrow(dm), nrow(da)), c(1685, 1614, 1997))
  expect_setequal(df$overlapping.genes[df$dmr_fdr < 0.05], c("C16orf75", "YTHDC1", "CCDC57"))
  expect_setequal(dm$overlapping.genes[dm$dmr_fdr < 0.05], c("CHMP6", "DSTN", "CUX1", "GALR1", "TMEM50B", "CENPN"))
  expect_equal(sum(da$dmr_fdr < 0.05), 7)
  ## "females had 10 modules ... males had 7 modules" (merged, grey excluded)
  mods <- function(s) { x <- load_default_wgcna_module_trait(s, merged = TRUE); sum(x[[1]] != "grey") }
  expect_equal(mods("female"), 10)
  expect_equal(mods("male"), 7)
})

test_that("Chapter 3: MR screen and colocalisation", {
  ## "The MR-prioritised set from the female candidate CpG list ... includes 14 CpGs"; male "15 CpGs"
  ef <- load_default_mr_estimates("female"); em <- load_default_mr_estimates("male")
  expect_equal(length(unique(ef$cpg[ef$FDR_stratum < 0.05])), 14)
  expect_equal(length(unique(em$cpg[em$FDR_stratum < 0.05])), 15)
  ## "colocalisation analysis supported a shared causal variant for only three of 27 distinct CpGs and refuted it for 18"
  co <- load_default_meth_coloc_results()
  expect_equal(nrow(co), 27)
  expect_equal(sum(grepl("^coloc-supported", co$verdict)), 3)
  expect_equal(sum(grepl("^coloc-refuted", co$verdict)), 18)
})

test_that("Chapter 3: diagnostic panel XGBoost nested-CV AUC for the female all-three panel (Figure 3.18)", {
  auc <- load_thesis_diagnostic_auc("p10", "female")
  x <- auc[auc$algorithm == "xgboost" & auc$evaluation == "Nested CV", "auc"]
  expect_equal(round(x, 3), 0.847)
})

test_that("Chapter 4: multi-omics performance tables", {
  ## Table 4.12: "DIABLO 0.404 ... 0.300 ... 0.498 ... 0.667"
  t29 <- rd("multiomics", "tables", "Table29_diablo_drugsex_performance.csv")
  auc_col <- grep("auc|auroc", names(t29), ignore.case = TRUE, value = TRUE)[1]
  expect_setequal(round(t29[[auc_col]], 3), c(0.404, 0.300, 0.498, 0.667))
  ## SNF performance includes both drugs ("0.335, 0.165, 0.320, 0.000" for adalimumab)
  t22 <- rd("multiomics", "tables", "Table22_snf_integration_performance.csv")
  expect_setequal(unique(t22$drug), c("Adalimumab", "Etanercept"))
  expect_setequal(round(t22$auroc[t22$drug == "Adalimumab"], 3), c(0.165, 0.335, 0.000, 0.320))
  ## "85.9% accuracy with adalimumab and 79% for etanercept"; "84.7% and 88%"
  t8 <- rd("multiomics", "tables", "Table8_benchmark_vs_published.csv")
  expect_true("0.79-0.859" %in% t8$value)
  expect_true("0.847-0.88" %in% t8$value)
})

test_that("Chapter 4: cross-omics MR genes and the 39 biomarker genes", {
  ## "The expression instrument was available for 1,477 genes, 32 of which had Mendelian randomisation support";
  ## men "1,478, 25"
  f <- rd("cross_omics", "tables", "cross_omics_eQTL_mQTL_female.csv")
  m <- rd("cross_omics", "tables", "cross_omics_eQTL_mQTL_male.csv")
  expect_equal(sum(f$eQTL_MR_FDR < 0.05 & f$in_eQTL_MR_panel %in% TRUE, na.rm = TRUE), 32)
  expect_equal(sum(m$eQTL_MR_FDR < 0.05 & m$in_eQTL_MR_panel %in% TRUE, na.rm = TRUE), 25)
  ## "Thirty-nine genes ... 7 Tier 1 and 26 Tier 2 female candidates and 5 Tier 1 and 22 Tier 2 male candidates"
  b <- rd("cross_omics", "tables", "CROSS_OMICS_39_BIOMARKERS_by_sex.csv")
  expect_equal(length(unique(b$gene)), 39)
  expect_equal(as.integer(table(b$sex, b$tier_short)[c("female", "male"), c("T1", "T2")]), c(7L, 5L, 26L, 22L))
})
