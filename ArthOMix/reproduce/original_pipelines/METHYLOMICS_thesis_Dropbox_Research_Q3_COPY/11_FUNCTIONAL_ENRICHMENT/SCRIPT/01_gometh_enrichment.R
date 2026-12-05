#!/usr/bin/env Rscript
# 01_gometh_enrichment.R -- GO (biological process) and KEGG over-
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(missMethyl); library(ggplot2) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "11_FUNCTIONAL_ENRICHMENT")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
dir.create(DIR$fig, showWarnings = FALSE, recursive = TRUE); dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)
T03 <- file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE"); T04 <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE")
T05 <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE"); T06 <- file.path(ROOT, "06_WGCNA", "TABLE")
T07 <- file.path(ROOT, "07_MODULE_DMR_CONVERGENCE", "TABLE"); T08 <- file.path(ROOT, "08_MENDELIAN_RANDOMISATION", "TABLE")
dmp <- readRDS(F$dmp_sva_rds)$female; universe_all <- if ("cpg" %in% names(dmp)) dmp$cpg else rownames(dmp)
universe_wgcna <- list(female = fread(file.path(T06, "module_assignment_female_merged10.csv"))$cpg, male = fread(file.path(T06, "module_assignment_male_merged10.csv"))$cpg)
rd <- function(f, filt = NULL) if (file.exists(f)) { d <- fread(f); if (!is.null(filt)) d <- filt(d); unique(d$cpg) } else NULL
top_mod <- lapply(c(female = "female", male = "male"), function(s) { mt <- fread(file.path(T06, sprintf("module_trait_%s_merged10.csv", s))); mt <- mt[module != "grey"][order(fdr_RA, p_RA)]; mt$module[1] })
log(sprintf("top module: female=%s, male=%s", top_mod$female, top_mod$male))
sets <- list(
  dmp_sva_female_FDR05         = list(cpgs = rd(file.path(T04, "gene_panel_female.csv")), bg = universe_all),
  dmp_sva_male_suggestive      = list(cpgs = rd(file.path(T04, "gene_panel_male_suggestive.csv")), bg = universe_all),
  interaction_all_60           = list(cpgs = rd(file.path(T03, "gene_panel_interaction.csv")), bg = universe_all),
  interaction_female_dominant  = list(cpgs = rd(file.path(T03, "gene_panel_interaction.csv"), function(d) d[dominant_sex == "F"]), bg = universe_all),
  interaction_male_dominant    = list(cpgs = rd(file.path(T03, "gene_panel_interaction.csv"), function(d) d[dominant_sex == "M"]), bg = universe_all),
  dmr_panel_female             = list(cpgs = rd(file.path(T05, "biomarker_panel_female.csv")), bg = universe_all),
  dmr_panel_male               = list(cpgs = rd(file.path(T05, "biomarker_panel_male.csv")), bg = universe_all),
  wgcna_top_module_female      = list(cpgs = rd(file.path(T06, "module_assignment_female_merged10.csv"), function(d) d[module == top_mod$female]), bg = universe_wgcna$female),
  wgcna_top_module_male        = list(cpgs = rd(file.path(T06, "module_assignment_male_merged10.csv"), function(d) d[module == top_mod$male]), bg = universe_wgcna$male),
  module_x_dmr_female          = list(cpgs = rd(file.path(T07, sprintf("%s_module_x_dmr_common_probes_female.csv", top_mod$female))), bg = universe_all),
  module_x_dmr_male            = list(cpgs = rd(file.path(T07, sprintf("%s_module_x_dmr_common_probes_male.csv", top_mod$male))), bg = universe_all),
  mr_prioritised_female        = list(cpgs = rd(file.path(T08, "FS_input_female.csv")), bg = universe_all),
  mr_prioritised_male          = list(cpgs = rd(file.path(T08, "FS_input_male.csv")), bg = universe_all),
  panel_female                 = list(cpgs = rd(fs_tab("ensemble_votes_female.csv"), function(d) d[n_votes >= 2]), bg = universe_all),
  panel_male                   = list(cpgs = rd(fs_tab("ensemble_votes_male.csv"), function(d) d[n_votes >= 2]), bg = universe_all))
summ <- list(); tops <- list()
for (nm in names(sets)) {
  s <- sets[[nm]]
  if (is.null(s$cpgs) || length(s$cpgs) < 3) { log(sprintf("%s: skipped (table absent or <3 CpGs)", nm)); summ[[nm]] <- data.table(set = nm, n_cpgs = length(s$cpgs), status = "skipped"); next }
  for (coll in c("GO", "KEGG")) {
    r <- tryCatch(suppressMessages(gometh(sig.cpg = s$cpgs, all.cpg = s$bg, collection = coll, array.type = "450K", plot.bias = FALSE, prior.prob = TRUE)), error = function(e) { log(sprintf("%s %s failed: %s", nm, coll, conditionMessage(e))); NULL })
    if (is.null(r)) next
    r <- as.data.table(r, keep.rownames = "term_id")
    if (coll == "GO") r <- r[ONTOLOGY == "BP"]
    setnames(r, c("TERM", "Description"), c("term", "term"), skip_absent = TRUE)
    r <- r[order(FDR, P.DE)]
    fwrite(r, file.path(DIR$tab, sprintf("enrichment_%s_%s.csv", nm, coll)))
    n_sig <- sum(r$FDR < 0.05)
    summ[[paste(nm, coll)]] <- data.table(set = nm, collection = coll, n_cpgs = length(s$cpgs), n_background = length(s$bg), n_terms_FDR05 = n_sig,
                                          top_term = r$term[1], top_FDR = signif(r$FDR[1], 3), status = "ok")
    if (n_sig > 0) tops[[paste(nm, coll)]] <- head(r[FDR < 0.05], 5)[, .(set = nm, collection = coll, term, DE, N, FDR)]
    log(sprintf("%s %s: %d CpGs, %d terms at FDR<0.05 (top: %s, FDR %.2g)", nm, coll, length(s$cpgs), n_sig, r$term[1], r$FDR[1]))
  }
}
summ <- rbindlist(summ, fill = TRUE); fwrite(summ, file.path(DIR$tab, "enrichment_summary.csv")); print(summ[, .(set, collection, n_cpgs, n_terms_FDR05, top_term)])
tops <- rbindlist(tops)
for (coll in c("GO", "KEGG")) {
  pd <- tops[collection == coll]; if (nrow(pd) == 0) next
  pd[, term := factor(term, levels = rev(unique(term)))]
  p <- ggplot(pd, aes(x = set, y = term, size = DE, colour = -log10(FDR))) + geom_point() + scale_colour_gradient(low = "#F5B7B1", high = "#922B21", name = "-log10 FDR") +
    labs(x = NULL, y = NULL, size = "CpG-linked genes") + theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(DIR$fig, sprintf("enrichment_dotplot_%s.png", coll)), p, width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res)
}
log("DONE")
