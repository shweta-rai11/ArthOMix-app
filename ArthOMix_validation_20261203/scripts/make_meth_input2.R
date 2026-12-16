suppressMessages(library(data.table))
d <- "/Users/swetarai/ArthOMix/ArthOMix/data/examples/methylomics_upload"
x <- fread(file.path(d,"gse71841_expression_matrix.csv")); M <- as.matrix(x[,-1]); rownames(M) <- x[[1]]
m1 <- fread("test_inputs/M1_gse71841_beta_top20000.csv")[[1]]
hasE <- requireNamespace("EpiDISH", quietly=TRUE); cat("EpiDISH:", hasE, "\n")
if (hasE) { data(centDHSbloodDMC.m, package="EpiDISH"); ref <- rownames(centDHSbloodDMC.m) } else ref <- character(0)
ref <- intersect(ref, rownames(M)[complete.cases(M)]); cat("ref markers present:", length(ref), "\n")
keep <- union(m1[1:15000], ref); S <- round(M[keep,],4)
fwrite(data.table(probe=rownames(S),S),"test_inputs/M2_gse71841_beta_15000_plus_celltype_markers.csv"); cat(nrow(S),"rows\n")
me <- read.csv("test_inputs/M1_gse71841_meta.csv"); set.seed(20261203); p <- me
for (s in unique(me$sex)) { i <- which(me$sex==s); p$group[i] <- sample(me$group[i]) }
cat("labels changed:", sum(p$group!=me$group), "\n"); print(table(p$group,p$sex)); write.csv(p,"test_inputs/M3_gse71841_meta_PERMUTED_labels.csv",row.names=FALSE)
if (hasE) { e <- EpiDISH::epidish(S, centDHSbloodDMC.m, method="CP"); write.csv(round(e$estF,6),"raw_outputs/V111_epidish_cp_independent.csv"); print(round(colMeans(e$estF),4)) }
