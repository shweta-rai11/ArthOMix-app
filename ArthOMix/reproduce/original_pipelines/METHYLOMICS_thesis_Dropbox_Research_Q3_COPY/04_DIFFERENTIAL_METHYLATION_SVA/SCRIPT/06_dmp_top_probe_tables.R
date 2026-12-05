#!/usr/bin/env Rscript
# 06_dmp_top_probe_tables.R -- annotated top-probe tables in the column layout of
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({library(data.table); library(openxlsx); library(IlluminaHumanMethylation450kanno.ilmn12.hg19)})
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA")
DIR$tab <- file.path(STAGE_DIR, "TABLE")
N_TOP_MALE <- 10
SUGGESTIVE <- 1e-4

pos  <- as.data.table(readRDS(F$cpg_pos_rds))[, .(cpg, chr, pos)]
dmpF <- fread(file.path(DIR$tab, "dmp_female_full.csv"))
dmpM <- fread(file.path(DIR$tab, "dmp_male_full.csv"))
dmpC <- fread(file.path(DIR$tab, "dmp_combined_full.csv"))
dmpI <- fread(file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE", "interaction_dmp_full.csv"))

uniq_semicolon <- function(x) vapply(strsplit(x, ";", fixed = TRUE),
                                     function(v) paste(unique(v), collapse = ";"), character(1))
annotate_cpgs <- function(cpgs) {
  a <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)[cpgs, c("UCSC_RefGene_Name", "UCSC_RefGene_Group")]
  data.table(cpg = cpgs, gene = uniq_semicolon(a$UCSC_RefGene_Name), gene_region = uniq_semicolon(a$UCSC_RefGene_Group))
}

## the reference table's first eight columns, for the CpGs `keep` of model `own`
make_table <- function(own, keep) {
  tt <- own[cpg %in% keep, .(cpg, dbeta, p_bacon, fdr_bacon)]
  tt <- merge(tt, pos, by = "cpg", all.x = TRUE)
  tt <- merge(tt, annotate_cpgs(tt$cpg), by = "cpg", all.x = TRUE)
  tt[gene == "", `:=`(gene = NA_character_, gene_region = NA_character_)]
  setorder(tt, p_bacon)
  tt[, .(probe_id = cpg, chr = sub("^chr", "", chr), position = pos, gene, gene_region,
         delta_beta = dbeta, p_value = p_bacon, adj_p = fdr_bacon)]
}

tabF <- make_table(dmpF, dmpF[fdr_bacon < 0.05, cpg])
tabM <- make_table(dmpM, dmpM[p_bacon < SUGGESTIVE][order(p_bacon)][seq_len(min(N_TOP_MALE, .N)), cpg])
tabC <- make_table(dmpC, dmpC[fdr_bacon < 0.05, cpg])

## sex x group interaction: CpGs at Adj.P < 0.05 of the interaction term
tabI <- make_table(dmpI, dmpI[fdr_bacon < 0.05, cpg])[, delta_beta := NULL]
sexdb <- merge(dmpF[, .(probe_id = cpg, delta_beta_females = dbeta)], dmpM[, .(probe_id = cpg, delta_beta_males = dbeta)], by = "probe_id")
tabI <- merge(tabI, sexdb, by = "probe_id", all.x = TRUE, sort = FALSE)
tabI[, delta_beta_males_vs_females := delta_beta_males - delta_beta_females]
tabI[, dominant_sex := ifelse(abs(delta_beta_females) >= abs(delta_beta_males), "F", "M")]
## combined table: the sex difference at the same CpG (per-sex Delta-beta + interaction term)
tabC <- merge(tabC, sexdb, by = "probe_id", all.x = TRUE, sort = FALSE)
tabC[, delta_beta_males_vs_females := delta_beta_males - delta_beta_females]
tabC <- merge(tabC, dmpI[, .(probe_id = cpg, p_value_interaction = p_bacon, adj_p_interaction = fdr_bacon)], by = "probe_id", all.x = TRUE, sort = FALSE)
setorder(tabC, p_value)
stopifnot(!anyNA(tabC[, .(delta_beta_females, delta_beta_males, p_value_interaction, adj_p_interaction)]))
setcolorder(tabI, c("probe_id", "chr", "position", "gene", "gene_region", "delta_beta_females", "delta_beta_males",
                    "delta_beta_males_vs_females", "p_value", "adj_p", "dominant_sex"))
setorder(tabI, p_value)
## must agree with the interaction panel written by the interaction analysis itself
gpI <- fread(file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE", "gene_panel_interaction.csv"))
stopifnot(setequal(tabI$probe_id, gpI$cpg),
          all(abs(tabI$delta_beta_females - gpI[match(tabI$probe_id, cpg), dbeta_female]) < 1e-10),
          all(abs(tabI$delta_beta_males   - gpI[match(tabI$probe_id, cpg), dbeta_male])   < 1e-10),
          all(tabI$dominant_sex == gpI[match(tabI$probe_id, cpg), dominant_sex]))

log(sprintf("female: %d CpGs at Adj.P<0.05 | male: %d at Adj.P<0.05, top %d of %d suggestive written | combined: %d at Adj.P<0.05 (%d Bonferroni; %d hyper, %d hypo) | interaction: %d at Adj.P<0.05 (%d female-dominant, %d male-dominant)",
            nrow(tabF), sum(dmpM$fdr_bacon < 0.05), nrow(tabM), sum(dmpM$p_bacon < SUGGESTIVE),
            nrow(tabC), sum(tabC$p_value < 0.05 / nrow(dmpC)), sum(tabC$delta_beta > 0), sum(tabC$delta_beta < 0), nrow(tabI),
            sum(tabI$dominant_sex == "F"), sum(tabI$dominant_sex == "M")))

fwrite(tabF, file.path(DIR$tab, "DMP_female_SVA.csv"))
fwrite(tabM, file.path(DIR$tab, "DMP_male_SVA.csv"))
fwrite(tabC, file.path(DIR$tab, "DMP_COMBINED_SVA.csv"))
fwrite(tabI, file.path(DIR$tab, "DMP_sex_x_group_interaction.csv"))

## ---- Excel workbook, reference-style headers --------------------------------
hdr <- c(probe_id = "Probe ID", chr = "Chr", position = "Position", gene = "Gene", gene_region = "Gene Region",
         delta_beta = "Δβ", p_value = "P value", adj_p = "Adj.P",
         delta_beta_females = "Δβ Females", delta_beta_males = "Δβ Males",
         delta_beta_males_vs_females = "Δβ Males vs Females", dominant_sex = "Dominant sex",
         p_value_interaction = "P value (sex difference)", adj_p_interaction = "Adj.P (sex difference)")
note_anno <- "Chr, chromosome; Adj.P, adjusted p value. Positions are relative to the human reference genome hg19. Gene names and gene regions are those of the Illumina 450K manifest (UCSC RefGene); '-' = intergenic."
notes_strat <- c(note_anno,
  "Δβ is the difference in mean DNA methylation (beta value) between RA cases and controls (e.g. 0.054 = methylation 5.4 percentage points higher in RA; a negative value = lower in RA).",
  "P value is the bacon-corrected p value of the RA term of the surrogate-variable-adjusted model; Adj.P is its Benjamini-Hochberg false discovery rate across 412,492 CpGs.")
notes_int <- c(note_anno,
  "Δβ Females / Δβ Males: difference in mean DNA methylation (beta value) between RA cases and controls within each sex. Δβ Males vs Females = Δβ Males minus Δβ Females. Dominant sex: the sex with the larger absolute Δβ (F, female; M, male).",
  "P value is the bacon-corrected p value of the sex x group interaction term (does the RA effect differ between the sexes), from one model of both sexes fitted without surrogate variables; Adj.P is its Benjamini-Hochberg false discovery rate across 412,492 CpGs.")
sheets <- list(
  Female      = list(tab = tabF, notes = notes_strat, title = sprintf("Female model (training fold, n = 345): CpGs at Adj.P < 0.05 (%d)", nrow(tabF))),
  Male        = list(tab = tabM, notes = notes_strat, title = sprintf("Male model (training fold, n = 138): no CpG at Adj.P < 0.05; the %d strongest suggestive CpGs (P < 1e-4), NOT significant", nrow(tabM))),
  Combined    = list(tab = tabC, notes = c(notes_strat, "Both sexes fitted in one model with sex as a covariate (one RA effect shared by both sexes).",
                       "Test of a sex difference at the same CpG: Δβ Females / Δβ Males are the RA minus control differences within each sex, Δβ Males vs Females = Δβ Males minus Δβ Females; P value (sex difference) is the bacon-corrected p value of the sex x group interaction term at that CpG and Adj.P (sex difference) its Benjamini-Hochberg false discovery rate across 412,492 CpGs."),
                     title = sprintf("Combined model (training fold, n = 483, both sexes, sex as covariate): CpGs at Adj.P < 0.05 (%d)", nrow(tabC))),
  Interaction = list(tab = tabI, notes = notes_int,   title = sprintf("Sex x group interaction model (training fold, n = 483, both sexes): CpGs at Adj.P < 0.05 (%d)", nrow(tabI))),
  Interaction_8col = list(tab = tabI[, .(probe_id, chr, position, gene, gene_region, delta_beta_males_vs_females, p_value, adj_p)], notes = notes_int[c(1, 3)],
                          title = sprintf("Sex x group interaction model (training fold, n = 483, both sexes): CpGs at Adj.P < 0.05 (%d); Δβ Males vs Females = Δβ Males minus Δβ Females", nrow(tabI))))
bold <- createStyle(textDecoration = "bold"); sci <- createStyle(numFmt = "0.00E+00"); dec3 <- createStyle(numFmt = "0.000")
num0 <- createStyle(numFmt = '[>=1000000]#","###","###;[>=1000]#","###;0', halign = "right"); wrap <- createStyle(wrapText = TRUE, valign = "top")
## one workbook holding the sheet(s) `nms`
build_wb <- function(nms) {
  wb <- createWorkbook()
  for (nm in nms) {
  x <- sheets[[nm]]; tab <- copy(x$tab)
  tab[is.na(gene), `:=`(gene = "-", gene_region = "-")]
  if (all(grepl("^[0-9]+$", tab$chr))) tab[, chr := as.integer(chr)]   # numeric cell, not text (autosomes only)
  out <- as.data.frame(tab); names(out) <- hdr[names(tab)]
  addWorksheet(wb, nm)
  writeData(wb, nm, x$title, startRow = 1); addStyle(wb, nm, bold, rows = 1, cols = 1)
  writeData(wb, nm, out, startRow = 3, headerStyle = bold)
  rows <- 3 + seq_len(nrow(out))
  addStyle(wb, nm, num0, rows = rows, cols = 3, gridExpand = TRUE)
  for (j in which(grepl("^delta_beta", names(tab)))) addStyle(wb, nm, dec3, rows = rows, cols = j, gridExpand = TRUE)
  for (j in which(grepl("^(p_value|adj_p)", names(tab)))) addStyle(wb, nm, sci, rows = rows, cols = j, gridExpand = TRUE)
  nt <- x$notes
  for (k in seq_along(nt)) {
    r <- max(rows) + 1 + k
    writeData(wb, nm, nt[k], startRow = r); mergeCells(wb, nm, cols = 1:ncol(out), rows = r)
    addStyle(wb, nm, wrap, rows = r, cols = 1); setRowHeights(wb, nm, rows = r, heights = 32)
  }
  setColWidths(wb, nm, cols = 1:ncol(out), widths = (if (nm == "Interaction") c(13, 5, 13, 18, 16, 11, 9, 20, 11, 11, 13) else if (nm == "Combined") c(13, 5, 13, 18, 16, 8, 11, 11, 11, 9, 20, 22, 22) else if (nm == "Interaction_8col") c(13, 5, 13, 18, 16, 20, 11, 11) else c(13, 5, 13, 18, 16, 8, 11, 11))[1:ncol(out)])
  freezePane(wb, nm, firstActiveRow = 4)
  }
  wb
}
## each table as its own Excel file, same base name as its CSV
single <- list("DMP_female_SVA.xlsx" = "Female", "DMP_male_SVA.xlsx" = "Male", "DMP_COMBINED_SVA.xlsx" = "Combined",
               "DMP_sex_x_group_interaction.xlsx" = c("Interaction", "Interaction_8col"))
for (f in names(single)) saveWorkbook(build_wb(single[[f]]), file.path(DIR$tab, f), overwrite = TRUE)

print(tabF); print(tabM); print(tabC); print(tabI)
cat("Wrote DMP_female_SVA, DMP_male_SVA, DMP_COMBINED_SVA, DMP_sex_x_group_interaction (.csv and .xlsx)\nDONE\n")
