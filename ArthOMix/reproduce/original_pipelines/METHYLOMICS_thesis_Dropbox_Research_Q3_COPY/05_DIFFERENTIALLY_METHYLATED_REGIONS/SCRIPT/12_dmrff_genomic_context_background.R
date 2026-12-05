#!/usr/bin/env Rscript
# 12_dmrff_genomic_context_background.R -- is the promoter / CpG-island
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ChAMPdata) })
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

STAGE_DIR <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS")
DIR$tab <- file.path(STAGE_DIR, "TABLE")

P_SUGGESTIVE <- 1e-3
MAXGAP <- 500
PROMOTER <- c("TSS1500", "TSS200", "5'UTR", "1stExon"); GENEBODY <- c("Body", "3'UTR")

## ---- 1. annotation of the tested CpGs ------------------------------------------------
data("probe.features", package = "ChAMPdata", envir = environment())
pf <- as.data.table(get("probe.features"), keep.rownames = "cpg")
pf[, `:=`(ctx = fifelse(feature %in% PROMOTER, "Promoter", fifelse(feature %in% GENEBODY, "Gene body", "Intergenic")),
          cgi = as.character(cgi), pos = as.numeric(MAPINFO))]
tested <- fread(file.path(ROOT, "04_DIFFERENTIAL_METHYLATION_SVA", "TABLE", "dmp_female_full.csv"), select = "cpg")$cpg
bg <- pf[cpg %in% tested][order(CHR, pos)]
bg[, `:=`(d_prev = pos - data.table::shift(pos), d_next = data.table::shift(pos, type = "lead") - pos), by = CHR]
bg[, eligible := (!is.na(d_prev) & d_prev <= MAXGAP) | (!is.na(d_next) & d_next <= MAXGAP)]
logmsg(sprintf("%d tested CpGs, %.0f%% with another tested CpG within %d bp", nrow(bg), 100 * mean(bg$eligible), MAXGAP))

share <- function(d, lab) data.table(set = lab, n_cpg = nrow(d),
  pct_promoter = 100 * mean(d$ctx == "Promoter"), pct_gene_body = 100 * mean(d$ctx == "Gene body"), pct_intergenic = 100 * mean(d$ctx == "Intergenic"),
  pct_island = 100 * mean(d$cgi == "island"), pct_shore = 100 * mean(d$cgi == "shore"), pct_shelf = 100 * mean(d$cgi == "shelf"), pct_open_sea = 100 * mean(d$cgi == "opensea"))

## ---- 2. shares and region-level tests -------------------------------------------------
shares <- list(share(bg, "All tested CpGs"), share(bg[eligible == TRUE], sprintf("Tested CpGs with a neighbour within %d bp", MAXGAP)))
tests <- list()
for (s in c("female", "male")) {
  r <- fread(file.path(DIR$tab, sprintf("dmrff_%s_full.csv", s)))[n_cpgs >= 2]
  r[, `:=`(dir = ifelse(z > 0, "hyper", "hypo"), id = sprintf("%s:%d-%d", chr, start, end), tier = p_region < P_SUGGESTIVE)]
  shares[[length(shares) + 1]] <- share(bg[cpg %in% unique(unlist(strsplit(r$cpgs, ";")))], sprintf("%s: all candidate regions (%d)", s, nrow(r)))
  for (k in c("hyper", "hypo")) {
    t <- r[tier == TRUE & dir == k]
    shares[[length(shares) + 1]] <- share(bg[cpg %in% unlist(strsplit(t$cpgs, ";"))], sprintf("%s: descriptive tier, %s in RA (%d regions)", s, k, nrow(t)))
  }
  long <- merge(r[, .(cpg = unlist(strsplit(cpgs, ";"))), by = .(id, dir, tier)], bg[, .(cpg, ctx, cgi)], by = "cpg")
  reg <- long[, .(promoter = mean(ctx == "Promoter") >= 0.5, gene_body = mean(ctx == "Gene body") >= 0.5, island = mean(cgi == "island") >= 0.5), by = .(id, dir, tier)]
  for (v in c("promoter", "gene_body", "island")) for (k in c("hyper", "hypo")) {
    a <- reg[tier == TRUE & dir == k]; b <- reg[tier == FALSE]
    ft <- fisher.test(matrix(c(sum(a[[v]]), sum(!a[[v]]), sum(b[[v]]), sum(!b[[v]])), 2))
    tests[[length(tests) + 1]] <- data.table(sex = s, context = v, direction = k, n_tier = nrow(a), pct_tier = 100 * mean(a[[v]]),
                                             n_other_candidates = nrow(b), pct_other_candidates = 100 * mean(b[[v]]), odds_ratio = unname(ft$estimate), p = ft$p.value)
  }
}
shares <- rbindlist(shares); tests <- rbindlist(tests)
tests[, p_bonferroni := pmin(1, p * .N)]
fwrite(shares, file.path(DIR$tab, "dmrff_genomic_context_shares.csv"))
fwrite(tests, file.path(DIR$tab, "dmrff_genomic_context_region_test.csv"))
print(shares[, lapply(.SD, function(x) if (is.numeric(x)) round(x) else x)]); print(tests)
logmsg("done")
