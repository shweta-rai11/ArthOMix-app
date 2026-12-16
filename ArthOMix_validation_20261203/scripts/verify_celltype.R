suppressMessages(library(EpiDISH)); data(centDHSbloodDMC.m)
b <- as.matrix(read.csv("test_inputs/M2_gse71841_beta_15000_plus_celltype_markers.csv", row.names=1, check.names=FALSE))
app <- read.csv("raw_outputs/T119_mx_celltype_fractions.csv"); print(head(app,3)); mk <- read.csv("raw_outputs/T119_mx_celltype_markers_used.csv"); cat("markers used:", nrow(mk), " unique CpG:", length(unique(mk[[1]])), "\n")
W <- if (ncol(app)==3) { w <- reshape(app, idvar=names(app)[1], timevar=names(app)[2], direction="wide"); rownames(w) <- w[[1]]; w <- as.matrix(w[,-1]); colnames(w) <- sub(".*\\.","",colnames(w)); w } else { rownames(app) <- app[[1]]; as.matrix(app[,-1]) }
cmp <- function(ref, lab) { e <- epidish(b, ref, method="CP")$estF; e <- e[rownames(W), colnames(W)]; cat(lab, ": max|diff|", signif(max(abs(e-W)),3), " cor", round(cor(c(e),c(W)),5), "\n") }
cmp(centDHSbloodDMC.m, "all 333 markers")
cmp(centDHSbloodDMC.m[rownames(centDHSbloodDMC.m) %in% unique(mk[[1]]),], "app-selected markers")
cat("row sums app:", range(rowSums(W)), "\n"); print(round(colMeans(W),4))
ann_ok <- requireNamespace("IlluminaHumanMethylation450kanno.ilmn12.hg19", quietly=TRUE); cat("450k anno:", ann_ok, "\n")
if (ann_ok) { suppressMessages(library(IlluminaHumanMethylation450kanno.ilmn12.hg19)); a <- minfi::getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19); chr <- a[rownames(b), "chr"]; auto <- rownames(b)[!is.na(chr) & !chr %in% c("chrX","chrY")]
  cat("autosomal rows:", length(auto), " markers on sex chr:", sum(rownames(centDHSbloodDMC.m) %in% setdiff(rownames(b),auto)), "\n"); b <- b[auto,]
  cmp(centDHSbloodDMC.m, "autosomal, all markers"); cmp(centDHSbloodDMC.m[rownames(centDHSbloodDMC.m) %in% unique(mk[[1]]),], "autosomal, app-selected 182") }
