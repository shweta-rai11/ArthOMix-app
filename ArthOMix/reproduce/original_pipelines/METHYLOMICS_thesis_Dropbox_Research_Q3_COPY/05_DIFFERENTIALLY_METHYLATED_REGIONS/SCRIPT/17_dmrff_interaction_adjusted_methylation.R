#!/usr/bin/env Rscript
# 17_dmrff_interaction_adjusted_methylation.R -- covariate-adjusted methylation of the interaction DMRs
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(ChAMPdata); library(GenomicRanges) })
logmsg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")   # not log(): log() is shadowed elsewhere in this repo
DIR$tab <- file.path(ROOT, "05_DIFFERENTIALLY_METHYLATED_REGIONS", "TABLE")
sig <- fread(file.path(DIR$tab, "dmrff_interaction_noSV_significant.csv")); setorder(sig, p_region)
stopifnot(nrow(sig) >= 1, all(sig$model == "noSV"))
sig[, id := sprintf("%s:%d-%d", chr, start, end)]

beta  <- readRDS(F$beta_rds)
pheno <- readRDS(F$pheno_celltype_rds)
celltypes <- c("B", "NK", "CD4T", "CD8T", "Mono", "Neutro", "Eosino")
pheno <- pheno[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))][gsm %in% train_gsms()]
pheno[, group := factor(group, levels = c("Control", "RA"))][, sex := factor(sex, levels = c("F", "M"))][, smoking := factor(smoking)]
adj_ct <- setdiff(celltypes, names(which.max(sapply(celltypes, function(ct) mean(pheno[[ct]])))))
stopifnot(nrow(pheno) == 483)
cpgs <- unique(unlist(strsplit(sig$cpgs, ";"))); stopifnot(all(cpgs %in% rownames(beta)))
M <- pmin(pmax(beta[cpgs, pheno$gsm, drop = FALSE], 1e-6), 1 - 1e-6); M <- log2(M / (1 - M)); rm(beta); gc()

mod <- model.matrix(as.formula(paste("~ group * sex + age + smoking +", paste(adj_ct, collapse = " + "))), data = pheno)
keep <- c("(Intercept)", "groupRA", "sexM", "groupRA:sexM"); stopifnot(all(keep %in% colnames(mod)))
Z <- scale(mod[, setdiff(colnames(mod), keep), drop = FALSE], center = TRUE, scale = FALSE)   # nuisance terms, centred
X <- cbind(mod[, keep], Z)
adj <- rbindlist(lapply(seq_len(nrow(sig)), function(i) {
  k <- strsplit(sig$cpgs[i], ";")[[1]]; Mk <- M[k, , drop = FALSE]
  B  <- t(qr.solve(X, t(Mk)))                                                        # CpG x coefficient
  Ma <- Mk - B[, colnames(Z), drop = FALSE] %*% t(Z)                                 # remove the nuisance terms, keep level, group, sex and interaction
  data.table(id = sig$id[i], gene = sub(";.*", "", sig$genes[i]), gsm = pheno$gsm, sex = as.character(pheno$sex), group = as.character(pheno$group),
             beta_adj = colMeans(2^Ma / (1 + 2^Ma)))
}))
chk <- merge(adj[, .(d = (mean(beta_adj[group == "RA" & sex == "M"]) - mean(beta_adj[group == "Control" & sex == "M"])) -
                        (mean(beta_adj[group == "RA" & sex == "F"]) - mean(beta_adj[group == "Control" & sex == "F"]))), by = id], sig[, .(id, z)], by = "id")
print(chk); stopifnot(all(sign(chk$d) == sign(chk$z)))
saveRDS(adj, file.path(DIR$proc, "dmrff_interaction_dmr_adjusted.rds"))
fwrite(adj[, .(n = .N, mean_adj_beta = mean(beta_adj), sd = sd(beta_adj)), by = .(id, gene, sex, group)], file.path(DIR$tab, "dmrff_interaction_dmr_adjusted_group_means.csv"))

data("probe.features", package = "ChAMPdata", envir = environment()); pf <- get("probe.features")
ann <- data.table(cpg = rownames(pf), feature = as.character(pf$feature), cgi = as.character(pf$cgi))
sig[, `:=`(features = vapply(strsplit(cpgs, ";"), function(k) paste(unique(ann[match(k, cpg), feature]), collapse = ";"), ""),
           cgi = vapply(strsplit(cpgs, ";"), function(k) paste(unique(ann[match(k, cpg), cgi]), collapse = ";"), ""))]
to_gr <- function(d) GRanges(d$chr, IRanges(d$start, d$end))
sF <- fread(file.path(DIR$tab, "dmrff_female_significant.csv")); sM <- fread(file.path(DIR$tab, "dmrff_male_significant.csv"))
sig[, `:=`(overlaps_female_dmr = countOverlaps(to_gr(sig), to_gr(sF)) > 0, overlaps_male_dmr = countOverlaps(to_gr(sig), to_gr(sM)) > 0)]
fwrite(sig, file.path(DIR$tab, "dmrff_interaction_noSV_significant_annotated.csv"))
print(sig[, .(id, genes, features, cgi, overlaps_female_dmr, overlaps_male_dmr)])
logmsg("DONE")
