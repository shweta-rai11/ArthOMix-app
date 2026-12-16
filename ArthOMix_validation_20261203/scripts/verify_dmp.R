suppressMessages(library(limma))
b <- as.matrix(read.csv("test_inputs/M1_gse71841_beta_top20000.csv", row.names=1, check.names=FALSE))
me <- read.csv("test_inputs/M1_gse71841_meta.csv"); me <- me[match(colnames(b), me$sample),]
app <- read.csv("raw_outputs/T104_mx_dmp_limma_all_fdr1.csv")
cat("app rows", nrow(app), " direction table:\n"); print(table(app$direction, useNA="a"))
g <- factor(me$group, levels=c("HC","RA")); X <- model.matrix(~g)
bb <- pmin(pmax(b, 1e-6), 1-1e-6); M <- log2(bb/(1-bb))
for (nm in c("beta","M")) {
  Y <- if (nm=="beta") b else M
  tt <- topTable(eBayes(lmFit(Y, X)), coef=2, number=Inf, sort.by="none")
  m <- match(app$cpg, rownames(tt))
  cat(nm, ": max|p diff|", max(abs(tt$P.Value[m]-app$p_raw)), " max|fdr diff|", max(abs(tt$adj.P.Val[m]-app$fdr)), " cor(-log10p)", cor(-log10(tt$P.Value[m]), -log10(app$p_raw)), "\n")
}
db <- rowMeans(b[, g=="RA"]) - rowMeans(b[, g=="HC"])
cat("max |dbeta diff|", max(abs(db[app$cpg]-app$dbeta)), "\n")
tt <- topTable(eBayes(lmFit(M, X)), coef=2, number=Inf, sort.by="none")
chisq <- qchisq(tt$P.Value, 1, lower.tail=FALSE); cat("lambda (M) =", median(chisq)/qchisq(0.5,1), "\n")
tt2 <- topTable(eBayes(lmFit(b, X)), coef=2, number=Inf, sort.by="none"); cat("lambda (beta) =", median(qchisq(tt2$P.Value,1,lower.tail=FALSE))/qchisq(0.5,1), "\n")
cat("min FDR app", min(app$fdr), " n fdr<0.05", sum(app$fdr<0.05), "\n")
cat("sign(dbeta)>0:", sum(app$dbeta>0), " <0:", sum(app$dbeta<0), " ==0:", sum(app$dbeta==0), "\n")
