#!/usr/bin/env Rscript
# 04_mr_coloc.R -- Bayesian colocalisation (coloc.abf) between the GoDMC
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(coloc); library(ggplot2) })
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")
STAGE_DIR <- file.path(ROOT, "08_MENDELIAN_RANDOMISATION")
DIR$fig <- file.path(STAGE_DIR, "FIGURE"); DIR$tab <- file.path(STAGE_DIR, "TABLE")
CIS_WINDOW_BP <- 1e6; P12_MAIN <- 1e-5; P12_CONS <- 1e-6
fs <- rbind(fread(file.path(DIR$tab, "FS_input_female.csv"))[, sex := "female"], fread(file.path(DIR$tab, "FS_input_male.csv"))[, sex := "male"])
fs <- fs[, .(sex = paste(sort(unique(sex)), collapse = "+"), gene = gene[1], in_MHC = in_MHC[1], MR_pval = min(pval), tier = tier[which.min(pval)]), by = cpg]
cpg_pos <- readRDS(F$cpg_pos_rds)[cpg %in% fs$cpg]
om <- readRDS(F$mr_outcome_meta_rds); s_ra <- om$ncase / (om$ncase + om$ncontrol)
rows <- fread(file.path(DIR$proc, "godmc_candidate_rows.csv"))[cpg %in% fs$cpg]
rsid <- fread(file.path(DIR$proc, "godmc_snp_rsid_lookup.csv"))[, .(snp = name, rsid)]
log(sprintf("coloc for %d MR-prioritised CpGs; loading RA GWAS (~1 min)", nrow(fs)))
ra <- fread(F$ra_gwas_tsv_gz, select = c("variant_id", "chromosome", "base_pair_location", "beta", "standard_error"), col.names = c("SNP", "chr", "pos", "beta", "se"))

one <- function(id) {
  chr <- cpg_pos[cpg == id, chr]; pos <- cpg_pos[cpg == id, pos]; chr_num <- as.integer(sub("^chr", "", chr))
  m <- rows[cpg == id]; if (nrow(m) == 0) return(data.table(cpg = id, nsnps = 0L, status = "no GoDMC rows"))
  sp <- tstrsplit(m$snp, ":", fixed = TRUE); m[, `:=`(schr = sp[[1]], spos = as.integer(sp[[2]]))]
  m <- m[schr == chr & abs(spos - pos) <= CIS_WINDOW_BP]; m <- merge(m, rsid, by = "snp", all.x = TRUE)[!is.na(rsid) & grepl("^rs", rsid)]
  r <- ra[chr == chr_num & abs(pos - cpg_pos[cpg == id, pos]) <= CIS_WINDOW_BP]
  common <- intersect(m$rsid, r$SNP)
  if (length(common) < 10) return(data.table(cpg = id, nsnps = length(common), status = "not testable (<10 shared SNPs)"))
  mc <- m[rsid %in% common][!duplicated(rsid)][order(rsid)]; rc <- r[SNP %in% common][!duplicated(SNP)][order(SNP)]
  d1 <- list(snp = mc$rsid, beta = mc$beta_a1, varbeta = mc$se^2, N = mc$samplesize, MAF = pmin(mc$freq_a1, 1 - mc$freq_a1), type = "quant")
  d2 <- list(snp = rc$SNP, beta = rc$beta, varbeta = rc$se^2, s = s_ra, type = "cc")
  a <- tryCatch(suppressMessages(coloc.abf(d1, d2, p12 = P12_MAIN))$summary, error = function(e) NULL)
  b <- tryCatch(suppressMessages(coloc.abf(d1, d2, p12 = P12_CONS))$summary, error = function(e) NULL)
  if (is.null(a)) return(data.table(cpg = id, nsnps = length(common), status = "coloc.abf failed"))
  data.table(cpg = id, nsnps = as.integer(a["nsnps"]), status = "tested", PP.H0 = a["PP.H0.abf"], PP.H1 = a["PP.H1.abf"], PP.H2 = a["PP.H2.abf"], PP.H3 = a["PP.H3.abf"], PP.H4 = a["PP.H4.abf"],
             PP.H4_conservative = if (is.null(b)) NA_real_ else b["PP.H4.abf"], PP.H3_conservative = if (is.null(b)) NA_real_ else b["PP.H3.abf"])
}
res <- rbindlist(lapply(fs$cpg, one), fill = TRUE)
res <- merge(fs, res, by = "cpg", all.x = TRUE)
res[, verdict := fifelse(status != "tested", status, fifelse(PP.H4 >= 0.8, "coloc-supported (shared causal variant)", fifelse(PP.H3 >= 0.8, "coloc-refuted (distinct variants; MR estimate LD-confounded)", "inconclusive (<0.8 posterior for H3 or H4)")))]
setorder(res, -PP.H4, na.last = TRUE)
fwrite(res, file.path(DIR$tab, "coloc_results.csv"))
summ <- res[, .(n = .N), by = .(verdict)]; fwrite(summ, file.path(DIR$tab, "coloc_summary.csv")); print(summ)
tested <- res[status == "tested"]
if (nrow(tested)) {
  pd <- melt(tested[, .(cpg = paste(cpg, ifelse(is.na(gene) | gene == "", "", gene)), sex, PP.H3, PP.H4)], id.vars = c("cpg", "sex"))
  pd[, cpg := factor(cpg, levels = rev(unique(cpg)))]
  p <- ggplot(pd, aes(x = value, y = cpg, fill = variable)) + geom_col(position = "dodge") + geom_vline(xintercept = 0.8, linetype = "dashed") +
    facet_grid(sex ~ ., scales = "free_y", space = "free_y") + scale_fill_manual(values = c(PP.H3 = "grey60", PP.H4 = "#C0392B"), name = NULL) +
    labs(x = "posterior probability (coloc.abf, p12 = 1e-5)", y = NULL) + theme_bw(base_size = 9)
  ggsave(file.path(DIR$fig, "coloc_posteriors.png"), p, width = FIG$w / FIG$res, height = FIG$h / FIG$res, dpi = FIG$res)
}
log(sprintf("DONE: %d tested, %d supported (H4>=0.8), %d refuted (H3>=0.8)", nrow(tested), sum(tested$PP.H4 >= 0.8), sum(tested$PP.H3 >= 0.8)))
