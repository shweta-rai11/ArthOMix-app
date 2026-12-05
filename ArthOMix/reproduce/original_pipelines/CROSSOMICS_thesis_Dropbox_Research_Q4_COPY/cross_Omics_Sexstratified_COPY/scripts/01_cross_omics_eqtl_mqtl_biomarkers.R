#!/usr/bin/env Rscript
# =============================================================================
# 01_cross_omics_eqtl_mqtl_biomarkers.R
#
# Cross-omics eQTL/mQTL biomarker table, sex-stratified, RA. Built ENTIRELY
# from already-computed pipeline outputs -- no new statistics (no new MR, no
# new limma model) are fitted here; this script only JOINS existing per-omic
# result tables on gene symbol / CpG ID.
#
#   eQTL side (transcriptomics, Chapter 2 / Q2):
#     results/tables/MR_causal_FDR_{male,female}.csv
#       -- two-sample MR, exposure = blood cis-eQTL (eQTLGen Consortium,
#          Vosa et al. 2021, via OpenGWAS 'eqtl-a-<ENSG>'), outcome = RA
#          (Okada et al. 2014, OpenGWAS ieu-a-832), genes surviving pooled
#          BH-FDR < 0.05 (METHODS_2.6_mendelian_randomisation.md).
#
#   mQTL side (methylomics, Chapter 3 / Q3):
#     script07_ml_feature_selection/tables/ensemble_votes_{female,male}.csv
#       -- majority-vote (>=2/3 of LASSO/Boruta/SVM-RFE) candidate CpG panel
#          carried into MR (female n=12, male n=9; script08 header comment).
#     script08_mendelian_randomization/tables/mr_estimates_{male,female}.csv
#       -- two-sample MR, exposure = cis-mQTL (GoDMC, Min et al. 2021),
#          outcome = RA (Ishigaki et al. 2022, GCST90132223); only CpGs with
#          a usable GoDMC cis-mQTL instrument after F>=10 filtering + LD
#          clumping appear here (male: 2/9 candidate CpGs; female: 6/12).
#
#   Transcriptomics DEG (Q2):
#     results/tables/7_DEG_male_full.csv, 5_DEG_female_full.csv (limma on
#     GSE93272+GSE110169 training partition; sig = adj.P.Val<0.05, dir =
#     Up/Down in RA vs ns).
#
#   Methylomics DMP (Q3):
#     script03_dmp_sva_sexstratified/tables/dmp_{male,female}_full.csv
#     (limma on M-values, SVA-adjusted, bacon-corrected p, fdr_bacon =
#     BH-FDR of p_bacon; GSE42861). Female reaches genome-wide FDR<0.05
#     CpGs; male reaches ZERO genome-wide FDR<0.05 CpGs (n=196 vs n=491;
#     03_dmp_sva_sexstratified.R lines ~190-210). Male results are
#     therefore also reported at the pipeline's pre-registered "suggestive"
#     tier (nominal p_bacon < 1e-4, explicitly NOT genome-wide significant)
#     -- a real power limitation of the male stratum, carried through here
#     rather than hidden.
#
#   CpG -> gene annotation: cpg_positions_450k.rds (ChAMPdata::probe.features,
#   Morris et al. 2014) -- the SAME annotation object script08's own
#   instrument-prep step used, so gene symbols match the rest of the chapter.
#
# NOTE on the mQTL join: for a gene that entered the mQTL-MR candidate panel,
# the DMP row shown is that gene's EXACT candidate CpG (the CpG the mQTL/MR
# claim is actually about), not just "the gene's single most significant CpG
# anywhere on the array" -- a gene can carry many array probes with very
# different methylation behaviour, so those two things are not
# interchangeable. For genes that reached this table only via the eQTL-MR
# panel (no candidate CpG of their own), the gene's most significant
# (min p_bacon) annotated CpG is reported instead, since no single CpG claim
# is otherwise implied for that gene.
# =============================================================================
suppressMessages(library(data.table))

Q2  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q2_TRANSCRIPTOMICS_sexstratified_COPY/results/tables"
Q3  <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q3_METHYLOMICS_sexstratified_COPY/methylomics"
OUT <- "/Users/swetarai/THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q4_cross_Omics_sexstratified_COPY/cross_Omics_Sexstratified_COPY"
dir.create(file.path(OUT, "results"), showWarnings = FALSE, recursive = TRUE)

MALE_SUGGESTIVE_P <- 1e-4  # matches 03_dmp_sva_sexstratified.R male suggestive-panel threshold
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

## ---- 1. CpG -> gene annotation (ChAMPdata probe.features, hg19) -----------
cpg_pos <- readRDS(file.path(Q3, "data", "processed", "cpg_positions_450k.rds"))
cpg_pos[, gene := as.character(gene)]
cpg2gene <- setNames(cpg_pos$gene, cpg_pos$cpg)
cpg2chr  <- setNames(cpg_pos$chr, cpg_pos$cpg)   # chromosome of the CpG probe itself
cpg2pos  <- setNames(cpg_pos$pos, cpg_pos$cpg)   # hg19 base-pair position of the CpG probe itself
# NOTE: ChAMPdata::probe.features gives the CpG PROBE's own chr/position, not a
# separate gene-body start/end -- this is the only chromosome-location source
# used anywhere in this script (offline, no web lookups), so "chromosome
# location" below always means "where this specific CpG sits," which is
# within or immediately adjacent to the gene it is annotated to.

## ---- 2. eQTL-MR causal genes (transcriptomics side), per sex --------------
read_eqtl <- function(sex) {
  d <- fread(file.path(Q2, sprintf("MR_causal_FDR_%s.csv", sex)))
  d <- d[, .(gene, eQTL_MR_beta = b, eQTL_MR_pval = pval, eQTL_MR_OR = OR,
             eQTL_MR_OR_lo = OR_lo, eQTL_MR_OR_hi = OR_hi, eQTL_MR_FDR = FDR_pooled,
             eQTL_MR_direction = risk, eQTL_MHC_region = MHC_gene)]
  d[, eQTL_MR_significant := TRUE]  # file is already the FDR<0.05 subset
  d
}
eqtl <- list(male = read_eqtl("male"), female = read_eqtl("female"))

## ---- 3. mQTL-MR candidate genes (methylomics side), per sex ---------------
#    candidate panel = script07 ensemble-vote CpGs (n_votes>=2); MR result
#    only exists for the subset with a usable GoDMC cis-instrument.
read_mqtl <- function(sex) {
  ev <- fread(file.path(Q3, "script07_ml_feature_selection", "tables",
                         sprintf("ensemble_votes_%s.csv", sex)))
  ev <- ev[n_votes >= 2, .(cpg, n_votes)]
  ev[, gene := cpg2gene[cpg]]
  ev[is.na(gene), gene := ""]

  mr <- fread(file.path(Q3, "script08_mendelian_randomization", "tables",
                         sprintf("mr_estimates_%s.csv", sex)))
  mr <- mr[, .(cpg = exposure, mQTL_MR_nsnp = nsnp, mQTL_MR_beta = b,
               mQTL_MR_se = se, mQTL_MR_pval = pval)]

  ev <- merge(ev, mr, by = "cpg", all.x = TRUE)
  ev[, mQTL_instrument_available := !is.na(mQTL_MR_pval)]
  ev[, mQTL_MR_significant := !is.na(mQTL_MR_pval) & mQTL_MR_pval < 0.05]
  ev
}
mqtl <- list(male = read_mqtl("male"), female = read_mqtl("female"))

## ---- 4. DEG (transcriptomics), per sex -- full gene list ------------------
deg_file <- c(male = "7_DEG_male_full.csv", female = "5_DEG_female_full.csv")
read_deg <- function(sex) {
  d <- fread(file.path(Q2, deg_file[[sex]]))
  d <- d[, .(gene, DEG_logFC = logFC, DEG_P = P.Value, DEG_adjP = adj.P.Val,
             DEG_significant = as.logical(sig), DEG_direction = dir)]
  setkey(d, gene)
  d
}
deg <- list(male = read_deg("male"), female = read_deg("female"))

## ---- 5. DMP (methylomics), per sex -----------------------------------------
#    dmp_full   : one row per CpG, keyed by cpg  -- for the exact mQTL candidate CpG
#    dmp_by_gene: one row per gene = its single most significant (min p_bacon) CpG
dmp_file <- c(male = "dmp_male_full.csv", female = "dmp_female_full.csv")
read_dmp <- function(sex) {
  d <- fread(file.path(Q3, "script03_dmp_sva_sexstratified", "tables", dmp_file[[sex]]))
  d[, gene := cpg2gene[cpg]]
  d[is.na(gene), gene := ""]
  d[, DMP_direction := ifelse(dbeta > 0, "hyper", "hypo")]
  d[, DMP_genomewide_significant := fdr_bacon < 0.05]
  d[, DMP_suggestive := p_bacon < MALE_SUGGESTIVE_P]
  setnames(d, c("dbeta", "p_bacon", "fdr_bacon"), c("DMP_dbeta", "DMP_p_bacon", "DMP_fdr_bacon"))

  full <- copy(d)
  setkey(full, cpg)

  by_gene <- d[gene != ""][order(DMP_p_bacon)]
  by_gene <- by_gene[!duplicated(gene)]
  setnames(by_gene, "cpg", "DMP_top_cpg")
  setkey(by_gene, gene)

  list(full = full, by_gene = by_gene)
}
dmp <- list(male = read_dmp("male"), female = read_dmp("female"))

## ---- 5b. DMR (methylomics, region-level), per sex --------------------------
#    DMRcate region-level test (Section 2.BB): seeds regions from nominal
#    p<0.05 single-CpG statistics, reports a Stouffer-combined region p-value,
#    then Benjamini-Hochberg-corrected ACROSS CANDIDATE REGIONS within each
#    stratum (dmr_fdr; region-level FDR<0.05 = significant). This is the
#    layer that gives the male stratum genuine methylation signal despite
#    ZERO single-CpG genome-wide-significant DMPs (2,182/3,414 candidate
#    male regions reach dmr_fdr<0.05; METHODS_dmr_sexstratified.md
#    Section 2.BB.5). A region can overlap >1 gene (overlapping.genes is a
#    ", "-delimited list); each gene is credited with its own most
#    significant (min dmr_fdr) overlapping region.
dmr_file <- c(male = "dmr_male_full.csv", female = "dmr_female_full.csv")
read_dmr <- function(sex) {
  d <- fread(file.path(Q3, "script04_dmr_sexstratified", "tables", dmr_file[[sex]]))
  d[, dmr_id := sprintf("%s:%d-%d", seqnames, start, end)]
  d[, DMR_direction := ifelse(meandiff > 0, "hyper", "hypo")]
  d[, DMR_significant := dmr_fdr < 0.05]
  genes_split <- strsplit(d$`overlapping.genes`, ", ", fixed = TRUE)
  exploded <- d[rep(seq_len(.N), lengths(genes_split))]
  exploded[, gene := unlist(genes_split)]
  exploded <- exploded[!is.na(gene) & gene != ""]
  exploded <- exploded[order(dmr_fdr)][!duplicated(gene)]
  setnames(exploded, c("no.cpgs", "meandiff", "dmr_fdr"),
           c("DMR_ncpgs", "DMR_meandiff", "DMR_fdr"))
  setkey(exploded, gene)
  exploded[, .(gene, dmr_id, DMR_ncpgs, DMR_meandiff, DMR_fdr, DMR_direction, DMR_significant)]
}
dmr <- list(male = read_dmr("male"), female = read_dmr("female"))

## ---- 6. Assemble final per-sex cross-omics table ---------------------------
build_sex_table <- function(sex) {
  eqtl_genes <- unique(eqtl[[sex]]$gene)
  mqtl_gene_rows <- mqtl[[sex]][gene != ""]
  mqtl_genes <- unique(mqtl_gene_rows$gene)
  all_genes <- sort(union(eqtl_genes, mqtl_genes))

  rows <- vector("list", length(all_genes))
  for (i in seq_along(all_genes)) {
    g <- all_genes[i]
    row <- list(sex = sex, gene = g,
                in_eQTL_MR_panel = g %in% eqtl_genes,
                in_mQTL_MR_panel = g %in% mqtl_genes)

    # eQTL-MR evidence
    if (row$in_eQTL_MR_panel) {
      e <- eqtl[[sex]][gene == g][1]
      row <- c(row, list(eQTL_MR_OR = e$eQTL_MR_OR, eQTL_MR_pval = e$eQTL_MR_pval,
                          eQTL_MR_FDR = e$eQTL_MR_FDR, eQTL_MR_direction = e$eQTL_MR_direction,
                          eQTL_MHC_region = e$eQTL_MHC_region, eQTL_MR_significant = TRUE))
    } else {
      row <- c(row, list(eQTL_MR_OR = NA_real_, eQTL_MR_pval = NA_real_, eQTL_MR_FDR = NA_real_,
                          eQTL_MR_direction = NA_character_, eQTL_MHC_region = NA, eQTL_MR_significant = FALSE))
    }

    # mQTL-MR evidence (report the candidate CpG for this gene; panels are 1 CpG -> 1 gene here)
    if (row$in_mQTL_MR_panel) {
      m <- mqtl_gene_rows[gene == g][order(mQTL_MR_pval, na.last = TRUE)][1]
      row <- c(row, list(mQTL_candidate_cpg = m$cpg,
                          mQTL_instrument_available = isTRUE(m$mQTL_instrument_available),
                          mQTL_MR_beta = m$mQTL_MR_beta, mQTL_MR_pval = m$mQTL_MR_pval,
                          mQTL_MR_significant = isTRUE(m$mQTL_MR_significant)))
    } else {
      row <- c(row, list(mQTL_candidate_cpg = NA_character_, mQTL_instrument_available = FALSE,
                          mQTL_MR_beta = NA_real_, mQTL_MR_pval = NA_real_, mQTL_MR_significant = FALSE))
    }

    # DEG (transcriptomics)
    dd <- deg[[sex]][gene == g]
    if (nrow(dd) > 0) {
      dd <- dd[order(DEG_adjP)][1]
      row <- c(row, list(DEG_logFC = dd$DEG_logFC, DEG_adjP = dd$DEG_adjP,
                          DEG_direction = dd$DEG_direction, DEG_significant = isTRUE(dd$DEG_significant)))
    } else {
      row <- c(row, list(DEG_logFC = NA_real_, DEG_adjP = NA_real_,
                          DEG_direction = "not measured", DEG_significant = FALSE))
    }

    # DMP (methylomics): exact mQTL candidate CpG if this gene has one,
    # else the gene's own most significant annotated CpG.
    md <- NULL; dmp_top_cpg <- NA_character_
    if (row$in_mQTL_MR_panel && !is.na(row$mQTL_candidate_cpg) &&
        row$mQTL_candidate_cpg %in% dmp[[sex]]$full$cpg) {
      md <- dmp[[sex]]$full[cpg == row$mQTL_candidate_cpg][1]
      dmp_top_cpg <- row$mQTL_candidate_cpg
    } else if (g %in% dmp[[sex]]$by_gene$gene) {
      md <- dmp[[sex]]$by_gene[gene == g][1]
      dmp_top_cpg <- md$DMP_top_cpg
    }

    if (!is.null(md)) {
      row <- c(row, list(DMP_top_cpg = dmp_top_cpg,
                          DMP_cpg_chr = unname(cpg2chr[dmp_top_cpg]), DMP_cpg_pos_hg19 = unname(cpg2pos[dmp_top_cpg]),
                          DMP_dbeta = md$DMP_dbeta,
                          DMP_fdr_bacon = md$DMP_fdr_bacon, DMP_direction = md$DMP_direction,
                          DMP_genomewide_significant = isTRUE(md$DMP_genomewide_significant),
                          DMP_suggestive_only = isTRUE(md$DMP_suggestive) && !isTRUE(md$DMP_genomewide_significant)))
    } else {
      row <- c(row, list(DMP_top_cpg = NA_character_, DMP_cpg_chr = NA_character_, DMP_cpg_pos_hg19 = NA_integer_,
                          DMP_dbeta = NA_real_, DMP_fdr_bacon = NA_real_,
                          DMP_direction = "not annotated", DMP_genomewide_significant = FALSE,
                          DMP_suggestive_only = FALSE))
    }

    # DMR (methylomics, region-level): this gene's most significant overlapping region, if any.
    if (g %in% dmr[[sex]]$gene) {
      rd <- dmr[[sex]][gene == g][1]
      row <- c(row, list(DMR_id = rd$dmr_id, DMR_ncpgs = rd$DMR_ncpgs, DMR_meandiff = rd$DMR_meandiff,
                          DMR_fdr = rd$DMR_fdr, DMR_direction = rd$DMR_direction,
                          DMR_significant = isTRUE(rd$DMR_significant)))
    } else {
      row <- c(row, list(DMR_id = NA_character_, DMR_ncpgs = NA_integer_, DMR_meandiff = NA_real_,
                          DMR_fdr = NA_real_, DMR_direction = "no overlapping DMR", DMR_significant = FALSE))
    }

    # chr/position of the mQTL candidate CpG itself (if this gene has one) --
    # same offline ChAMPdata annotation source as DMP_cpg_chr/pos above.
    row$mQTL_cpg_chr <- if (!is.na(row$mQTL_candidate_cpg)) unname(cpg2chr[row$mQTL_candidate_cpg]) else NA_character_
    row$mQTL_cpg_pos_hg19 <- if (!is.na(row$mQTL_candidate_cpg)) unname(cpg2pos[row$mQTL_candidate_cpg]) else NA_integer_

    # DEG direction x DMP direction combination -- descriptive only; NA unless
    # BOTH a DEG call (Up/Down, not "ns"/"not measured") and a DMP direction
    # (hyper/hypo, not "not annotated") exist for this gene. Whether either
    # side is itself statistically significant is reported separately
    # (DEG_significant, DMP_genomewide_significant/DMP_suggestive_only) --
    # this column is direction only, and must not be read as significance.
    deg_d <- row$DEG_direction; dmp_d <- row$DMP_direction
    row$direction_combo <- if (deg_d %in% c("Up in RA", "Down in RA") && dmp_d %in% c("hyper", "hypo")) {
      sprintf("%s / %s", dmp_d, ifelse(deg_d == "Up in RA", "up", "down"))
    } else {
      NA_character_
    }

    row$methylation_significant_DMP_or_DMR <- isTRUE(row$DMP_genomewide_significant) || isTRUE(row$DMR_significant)
    row$cross_omics_significant_both_layers <- isTRUE(row$DEG_significant) && isTRUE(row$DMP_genomewide_significant)
    row$cross_omics_significant_DEG_and_DMR <- isTRUE(row$DEG_significant) && isTRUE(row$DMR_significant)
    rows[[i]] <- as.data.table(row)
  }

  out <- rbindlist(rows, fill = TRUE)
  col_order <- c(
    "sex", "gene", "in_eQTL_MR_panel", "in_mQTL_MR_panel",
    "eQTL_MR_OR", "eQTL_MR_pval", "eQTL_MR_FDR", "eQTL_MR_direction", "eQTL_MHC_region", "eQTL_MR_significant",
    "mQTL_candidate_cpg", "mQTL_cpg_chr", "mQTL_cpg_pos_hg19", "mQTL_instrument_available", "mQTL_MR_beta", "mQTL_MR_pval", "mQTL_MR_significant",
    "DEG_logFC", "DEG_adjP", "DEG_direction", "DEG_significant",
    "DMP_top_cpg", "DMP_cpg_chr", "DMP_cpg_pos_hg19", "DMP_dbeta", "DMP_fdr_bacon", "DMP_direction", "DMP_genomewide_significant", "DMP_suggestive_only",
    "DMR_id", "DMR_ncpgs", "DMR_meandiff", "DMR_fdr", "DMR_direction", "DMR_significant",
    "direction_combo", "methylation_significant_DMP_or_DMR", "cross_omics_significant_both_layers", "cross_omics_significant_DEG_and_DMR"
  )
  out[, ..col_order]
}

male_tab   <- build_sex_table("male")
female_tab <- build_sex_table("female")

fwrite(male_tab,   file.path(OUT, "results", "cross_omics_eQTL_mQTL_male_R.csv"))
fwrite(female_tab, file.path(OUT, "results", "cross_omics_eQTL_mQTL_female_R.csv"))
fwrite(rbindlist(list(male_tab, female_tab)), file.path(OUT, "results", "cross_omics_eQTL_mQTL_combined_R.csv"))

## ---- 7. Console summary (sanity check) -------------------------------------
for (sex_lbl in c("MALE", "FEMALE")) {
  tab <- if (sex_lbl == "MALE") male_tab else female_tab
  log(sprintf("=== %s ===", sex_lbl))
  log(sprintf("total candidate genes (eQTL union mQTL panel): %d", nrow(tab)))
  log(sprintf("  in eQTL-MR panel: %d", sum(tab$in_eQTL_MR_panel)))
  log(sprintf("  in mQTL-MR panel: %d", sum(tab$in_mQTL_MR_panel)))
  log(sprintf("  DEG significant (adj.P<0.05): %d", sum(tab$DEG_significant)))
  log(sprintf("  DMP genome-wide significant (FDR<0.05): %d", sum(tab$DMP_genomewide_significant)))
  log(sprintf("  DMP suggestive only (p_bacon<1e-4, not FDR<0.05): %d", sum(tab$DMP_suggestive_only)))
  log(sprintf("  cross-omics significant in BOTH DEG and DMP: %d", sum(tab$cross_omics_significant_both_layers)))
  both <- tab[cross_omics_significant_both_layers == TRUE]
  if (nrow(both) > 0) log(paste("  genes:", paste(both$gene, collapse = ", ")))
}

log("Wrote:")
log(file.path(OUT, "results", "cross_omics_eQTL_mQTL_male_R.csv"))
log(file.path(OUT, "results", "cross_omics_eQTL_mQTL_female_R.csv"))
log(file.path(OUT, "results", "cross_omics_eQTL_mQTL_combined_R.csv"))
