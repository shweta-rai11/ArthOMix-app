suppressMessages(library(limma))
b <- as.matrix(read.csv("test_inputs/M1_gse71841_beta_top20000.csv", row.names=1, check.names=FALSE))
me <- read.csv("test_inputs/M1_gse71841_meta.csv"); me <- me[match(colnames(b), me$sample),]
bb <- pmin(pmax(b, 1e-6), 1-1e-6); M <- log2(bb/(1-bb)); g <- factor(me$group, levels=c("HC","RA"))
chk <- function(file, X, keep=rep(TRUE,ncol(M))) { app <- read.csv(file); tt <- topTable(eBayes(lmFit(M[,keep], X)), coef=2, number=Inf, sort.by="none"); m <- match(app$cpg, rownames(tt))
  cat(basename(file), ": n", nrow(app), " max|p diff|", signif(max(abs(tt$P.Value[m]-app$p_raw)),3), " lambda", round(median(qchisq(tt$P.Value,1,lower.tail=FALSE))/qchisq(.5,1),3), " min fdr", signif(min(app$fdr),3), " n<0.05", sum(app$fdr<0.05), "\n") }
chk("raw_outputs/T105_mx_dmp_limma_sex_age_fdr1.csv", model.matrix(~g+factor(me$sex)+me$age))
f <- me$sex=="F"; chk("raw_outputs/T106_mx_dmp_limma_female_fdr1.csv", model.matrix(~g[f]), f)
a <- read.csv("raw_outputs/T103_mx_dmp_sva_all.csv"); r <- read.csv("raw_outputs/T103b_mx_dmp_sva_all_rerun.csv")
cat("SVA rerun identical cpg set:", setequal(a$cpg, r$cpg), " max|p_bacon diff|", max(abs(a$p_bacon-r$p_bacon[match(a$cpg,r$cpg)])), " max|p_raw diff|", max(abs(a$p_raw-r$p_raw[match(a$cpg,r$cpg)])), "\n")
# independent SVA + bacon
ok <- requireNamespace("sva", quietly=TRUE) && requireNamespace("bacon", quietly=TRUE); cat("sva+bacon available:", ok, "\n")
if (ok) { mod1 <- model.matrix(~g); mod0 <- model.matrix(~1, data=me); set.seed(1)
  sv <- sva::sva(M, mod1, mod0, method="irw"); cat("n.sv", sv$n.sv, "\n")
  X <- cbind(mod1, sv$sv); tt <- topTable(eBayes(lmFit(M, X)), coef=2, number=Inf, sort.by="none")
  cat("lambda before bacon", round(median(qchisq(tt$P.Value,1,lower.tail=FALSE))/qchisq(.5,1),3), "\n")
  m <- match(a$cpg, rownames(tt)); cat("max|t diff|", max(abs(tt$t[m]-a$t)), " max|p_raw diff|", max(abs(tt$P.Value[m]-a$p_raw)), "\n")
  res <- sapply(1:3, function(s){ set.seed(s); bc <- bacon::bacon(teststatistics=tt$t, verbose=FALSE); p <- as.numeric(bacon::pval(bc)); c(infl=bacon::inflation(bc), bias=bacon::bias(bc), nsig=sum(p.adjust(p,"BH")<0.05), maxdiff=max(abs(p[m]-a$p_bacon))) }); print(round(res,5)) }
