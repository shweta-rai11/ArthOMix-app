# Read-only check of the preloaded Female-Adalimumab cell: are the 50 genes / 100 CpGs outcome-pre-selected?
f <- readRDS("/Users/swetarai/ArthOMix/ArthOMix/data/preloaded/multiomics/fits/diablo_drugsex_FEMALE_Adalimumab_fit.rds")
cat(class(f), "\n"); print(names(f)); print(sapply(f$X, dim)); print(table(f$Y)); print(f$keepX); print(f$ncomp)
y <- f$Y
out <- list()
for (b in names(f$X)) {
  X <- f$X[[b]]
  p <- apply(X, 2, function(v) tryCatch(t.test(v ~ y)$p.value, error=function(e) NA))
  cat(b, ": n features", ncol(X), " p<0.05:", sum(p<0.05,na.rm=TRUE), " p<0.01:", sum(p<0.01,na.rm=TRUE), " median p:", signif(median(p,na.rm=TRUE),3), " max p:", signif(max(p,na.rm=TRUE),3), "\n")
  cat("  KS test vs uniform p =", signif(ks.test(p, "punif")$p.value,3), "\n")
  out[[b]] <- data.frame(block=b, feature=colnames(X), welch_p=p)
}
write.csv(do.call(rbind,out), "raw_outputs/V140_mo_preloaded_cell_univariate_p.csv", row.names=FALSE)
