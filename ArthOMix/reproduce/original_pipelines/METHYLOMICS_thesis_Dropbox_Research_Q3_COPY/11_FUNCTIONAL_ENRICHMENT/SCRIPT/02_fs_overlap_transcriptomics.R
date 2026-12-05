#!/usr/bin/env Rscript
# 02_fs_overlap_transcriptomics.R -- genes shared between the transcriptomics
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({library(data.table); library(org.Hs.eg.db); library(IlluminaHumanMethylation450kanno.ilmn12.hg19)})
STAGE_DIR <- file.path(ROOT, "11_FUNCTIONAL_ENRICHMENT"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
dir.create(DIR$tab, showWarnings = FALSE, recursive = TRUE)
TX <- Sys.getenv("TX_ROOT", file.path(dirname(ROOT), "Research_Q2_TRANSCRIPTOMICS_sexstratified_COPY"))
stopifnot(dir.exists(TX))
T03 <- file.path(ROOT, "03_DIFFERENTIAL_METHYLATION", "TABLE"); T04 <- file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE")
T05 <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE")
TXT <- function(stage, f) file.path(TX, stage, "TABLE", f)
say <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

## ---- current HGNC symbols ---------------------------------------------------
cur <- keys(org.Hs.eg.db, "SYMBOL"); alias_keys <- keys(org.Hs.eg.db, "ALIAS")
harm <- function(x) {
  ux <- unique(x[!is.na(x) & x != ""]); out <- setNames(ux, ux)
  need <- ux[!ux %in% cur & ux %in% alias_keys]
  if (length(need)) {
    a <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = need, keytype = "ALIAS", columns = "SYMBOL"))
    a <- unique(a[!is.na(a$SYMBOL), ]); n <- table(a$ALIAS); u <- names(n)[n == 1]   # unambiguous aliases only
    out[u] <- a$SYMBOL[match(u, a$ALIAS)]
  }
  unname(out[x])
}

## ---- transcriptomics feature-selection genes -----------------------------------
vm <- fread(TXT("06_FEATURE_SELECTION", "FS_venn_membership.csv"))
vm[, gene_h := harm(gene)]
txfs <- vm[, .(tx_fs_gene_raw = paste(unique(gene), collapse = ";"),
               tx_fs_selectors = paste(unique(unlist(lapply(seq_len(.N), function(i)
                 c("LASSO", "RF", "SVM-RFE")[c(LASSO[i], RandomForest[i], SVM_RFE[i])]))), collapse = ";"),
               tx_fs_n_methods = max(n_methods), tx_fs_consensus = any(in_consensus),
               tx_fs_candidate_sets = paste(sprintf("%s (%d/3)", candidate_set, n_methods), collapse = "; ")),
           by = .(sex, gene = gene_h)]

## ---- methylomics feature-selection CpGs (every pipeline of stage 09) ----------------
srcs <- data.table(
  tag = c("Pipeline 2 MR-filtered", "Pipeline 2 MR-filtered no-MHC", "Pipeline 1 module x DMR", "Pipeline 1 module x DMR elastic-net",
          "LASSO+Boruta+RFE MR-filtered", "LASSO+Boruta+RFE module x DMR", "DMP-fed pool", "CellDMC pool"),
  suffix = c("", "_noMHC", "_moduledmr", "_moduledmr_enet", "_lbr", "_lbr_moduledmr", "_dmp", "_celldmc"),
  n_sel = c(3, 3, 3, 3, 3, 3, 3, 4), maj = c(2, 2, 2, 2, 2, 2, 2, 3))
mfs <- rbindlist(lapply(c("female", "male"), function(s) rbindlist(lapply(seq_len(nrow(srcs)), function(i) {
  f <- fs_tab(sprintf("ensemble_votes_%s%s.csv", s, srcs$suffix[i]))
  if (!file.exists(f)) { say("missing %s", basename(f)); return(NULL) }
  d <- fread(f)[n_votes >= 1, .(cpg, n_votes)]
  d[, `:=`(sex = s, pipeline = srcs$tag[i], n_sel = srcs$n_sel[i], majority = n_votes >= srcs$maj[i])]
}))))
mcpg <- mfs[, .(meth_fs_pipelines = paste(sprintf("%s [%d/%d]", pipeline, n_votes, n_sel), collapse = "; "),
                meth_fs_max_votes = max(n_votes), meth_fs_majority = any(majority)), by = .(sex, cpg)]
say("methylomics feature-selection CpGs: female %d, male %d", mcpg[sex == "female", .N], mcpg[sex == "male", .N])

## ---- CpG -> gene, gene region, island context (450K manifest) --------------------
ann <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
a <- as.data.table(ann[unique(mcpg$cpg), c("chr", "pos", "UCSC_RefGene_Name", "UCSC_RefGene_Group", "Relation_to_Island")], keep.rownames = "cpg")
pair <- a[, {n <- strsplit(UCSC_RefGene_Name, ";", fixed = TRUE)[[1]]; g <- strsplit(UCSC_RefGene_Group, ";", fixed = TRUE)[[1]]
             if (!length(n)) NULL else { if (length(g) != length(n)) g <- rep(g, length.out = length(n)); .(gene_raw = n, region_raw = g) }},
          by = .(cpg, chr, pos, island_relation = Relation_to_Island)]
pair <- pair[, .(gene_region = paste(unique(region_raw), collapse = "/")), by = .(cpg, chr, pos, island_relation, gene_raw)]
pair[, gene := harm(gene_raw)]

## ---- direction sources ----------------------------------------------------------------
dirs <- function(s) {
  S <- c(female = "Female", male = "Male")[[s]]
  e <- fread(TXT("02_DIFFERENTIAL_GENE_EXPRESSION", sprintf("DEG_%s_full.csv", s)))[, .(gene = harm(gene), tx_logFC = logFC, tx_FDR = adj.P.Val)]
  ea <- fread(TXT("02_DIFFERENTIAL_GENE_EXPRESSION", sprintf("DEG_celladjusted_%s.csv", s)))[, .(gene = harm(gene), tx_logFC_celladj = logFC_adj, tx_FDR_celladj = FDR_adj)]
  m4 <- fread(file.path(T04, sprintf("dmp_%s_full.csv", s)))[, .(cpg, dbeta_SVA = dbeta, meth_p_bacon = p_bacon, meth_FDR_bacon = fdr_bacon)]
  m3 <- fread(file.path(T03, sprintf("dmp_%s_full.csv", s)))[, .(cpg, dbeta_noSV = dbeta)]
  list(e = unique(e, by = "gene"), ea = unique(ea, by = "gene"), m = merge(m4, m3, by = "cpg", all.x = TRUE))
}
dmr_for <- function(s, cp) {
  r <- fread(file.path(T05, sprintf("dmrff_%s_full.csv", s)))[, .(chr, start, end, dmr_n_cpgs = n_cpgs, dmr_estimate = estimate_M, dmr_q_bh = q_bh_alltests)]
  r[, `:=`(dmr_region = sprintf("%s:%d-%d", chr, start, end), dmr_direction = ifelse(dmr_estimate > 0, "Hypermethylated", "Hypomethylated"))]
  setkey(r, chr, start, end)
  q <- unique(cp[, .(cpg, chr, s = pos, e = pos)]); setkey(q, chr, s, e)
  o <- foverlaps(q, r, by.x = c("chr", "s", "e"), by.y = c("chr", "start", "end"), nomatch = NULL)
  o <- o[order(dmr_q_bh)][, .SD[1], by = cpg]
  o[, .(cpg, dmr_region, dmr_n_cpgs, dmr_direction, dmr_q_bh)]
}

## ---- overlap per sex --------------------------------------------------------------------
out <- list(); summ <- list()
for (s in c("female", "male")) {
  tg <- txfs[sex == s]; mc <- mcpg[sex == s]
  mp <- merge(mc, pair, by = "cpg")                      # CpG x gene pairs (CpGs without a gene drop out here)
  common <- intersect(tg$gene, mp$gene)
  d <- dirs(s)
  x <- merge(tg[gene %in% common, !"sex"], mp[gene %in% common], by = "gene")
  x[, sex := s]
  x <- merge(x, d$e, by = "gene", all.x = TRUE); x <- merge(x, d$ea, by = "gene", all.x = TRUE)
  x <- merge(x, d$m, by = "cpg", all.x = TRUE)
  x <- merge(x, dmr_for(s, x), by = "cpg", all.x = TRUE)
  x[, `:=`(tx_direction   = ifelse(tx_logFC > 0, "Upregulated", "Downregulated"),
           meth_direction = ifelse(dbeta_SVA > 0, "Hypermethylated", "Hypomethylated"))]
  pat <- function(e, m) fifelse(is.na(e) | is.na(m), NA_character_, paste(sub("ed$", "ion", e), sub("ated$", "ation", m), sep = " / "))
  x[, pattern := pat(tx_direction, meth_direction)]
  x[, relationship := fifelse(is.na(pattern), NA_character_, fifelse(pattern %in% c("Upregulation / Hypomethylation", "Downregulation / Hypermethylation"), "inverse", "positive"))]
  x[, region_pattern := pat(tx_direction, dmr_direction)]
  x[, `:=`(tx_significant = tx_FDR < 0.05, tx_significant_celladj = tx_FDR_celladj < 0.05, meth_significant = meth_FDR_bacon < 0.05,
           dbeta_sign_agrees_noSV = sign(dbeta_SVA) == sign(dbeta_noSV))]
  out[[s]] <- x
  summ[[s]] <- data.table(sex = s, tx_fs_genes = tg[, uniqueN(gene)], tx_fs_consensus_genes = tg[tx_fs_consensus == TRUE, uniqueN(gene)],
    meth_fs_cpgs = mc[, .N], meth_fs_cpgs_with_gene = mp[, uniqueN(cpg)], meth_fs_genes = mp[, uniqueN(gene)],
    common_genes = length(common), common_cpgs = x[, uniqueN(cpg)], common_genes_list = paste(sort(common), collapse = "; "),
    inverse_pairs = x[relationship == "inverse", .N], positive_pairs = x[relationship == "positive", .N])
}
res <- rbindlist(out)
setcolorder(res, c("sex", "gene", "cpg", "chr", "pos", "gene_region", "island_relation",
  "tx_fs_selectors", "tx_fs_n_methods", "tx_fs_consensus", "tx_fs_candidate_sets",
  "meth_fs_pipelines", "meth_fs_max_votes", "meth_fs_majority",
  "tx_direction", "tx_logFC", "tx_FDR", "tx_significant", "tx_logFC_celladj", "tx_FDR_celladj", "tx_significant_celladj",
  "meth_direction", "dbeta_SVA", "meth_p_bacon", "meth_FDR_bacon", "meth_significant", "dbeta_noSV", "dbeta_sign_agrees_noSV",
  "pattern", "relationship", "dmr_region", "dmr_n_cpgs", "dmr_direction", "dmr_q_bh", "region_pattern"))
res[, gene_raw := NULL]; res[, tx_fs_gene_raw := NULL]
setorder(res, sex, gene, cpg)
fwrite(res, file.path(DIR$tab, "fs_overlap_transcriptomics_methylomics.csv"))
fwrite(rbindlist(summ), file.path(DIR$tab, "fs_overlap_transcriptomics_methylomics_summary.csv"))
print(rbindlist(summ)[, !"common_genes_list"], width = 200)
for (s in c("female", "male")) say("%s common genes: %s", s, summ[[s]]$common_genes_list)
