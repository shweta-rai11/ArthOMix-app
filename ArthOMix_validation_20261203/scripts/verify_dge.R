suppressMessages(library(limma))
base <- "/Users/swetarai/ArthOMix/ArthOMix/data/preloaded/transcriptomics/processed"
E <- readRDS(file.path(base,"combined_expr_batchcorrected.rds")); meta <- read.csv(file.path(base,"combined_meta.csv"))
cat("expr class:",class(E),"dim:",dim(E),"\n"); print(head(meta,3)); print(table(meta$group,meta$sex)); print(table(meta$dataset,meta$group))
E <- as.matrix(E); sid <- intersect(colnames(E), meta$sample); meta <- meta[match(sid,meta$sample),]; E <- E[,sid]
keep <- meta$group %in% c("HC","RA"); E<-E[,keep]; meta<-meta[keep,]; cat("n used:",ncol(E),"\n")
app <- read.csv("raw_outputs/T010_tx_dge_pooled_RAvsHC.csv")
g <- factor(meta$group, levels=c("HC","RA"))
# A: independent arithmetic: raw mean difference + Welch t
md <- rowMeans(E[,g=="RA"]) - rowMeans(E[,g=="HC"])
# B: limma replicate with array weights
des <- model.matrix(~0+g); colnames(des)<-c("HC","RA")
aw <- arrayWeights(E, des); fit <- eBayes(contrasts.fit(lmFit(E,des,weights=aw), makeContrasts(RA-HC,levels=des)))
tt <- topTable(fit, number=Inf, sort.by="none")
# C: plain limma no weights
fit0 <- eBayes(contrasts.fit(lmFit(E,des), makeContrasts(RA-HC,levels=des))); t0 <- topTable(fit0, number=Inf, sort.by="none")
m <- match(app$gene, rownames(E)); cat("genes in app:",nrow(app)," matched:",sum(!is.na(m)),"\n")
cmp <- function(lbl,x,y){ok<-is.finite(x)&is.finite(y); cat(sprintf("%-45s max|diff|=%.3g  cor=%.6f\n",lbl,max(abs(x[ok]-y[ok])),cor(x[ok],y[ok])))}
cmp("app logFC vs unweighted mean diff", app$logFC, md[m])
cmp("app logFC vs limma+arrayWeights", app$logFC, tt$logFC[m])
cmp("app t vs limma+arrayWeights", app$t, tt$t[m])
cmp("app log10P vs limma+arrayWeights", log10(app$P.Value), log10(tt$P.Value[m]))
cmp("app adjP vs limma+arrayWeights", app$adj.P.Val, tt$adj.P.Val[m])
cmp("app adjP vs p.adjust(app P, BH)", app$adj.P.Val, p.adjust(app$P.Value,"BH"))
cmp("app logFC vs plain limma", app$logFC, t0$logFC[m])
sig <- function(t,l=0.5) c(n=sum(t$adj.P.Val<0.05 & abs(t$logFC)>l), up=sum(t$adj.P.Val<0.05 & t$logFC>l), down=sum(t$adj.P.Val<0.05 & t$logFC< -l))
cat("APP file: sig",sum(app$significant)," up",sum(app$direction=="Up")," down",sum(app$direction=="Down"),"\n")
cat("recount from app columns:"); print(sig(app)); cat("at 0.1:"); print(sig(app,0.1)); cat("at 1.0:"); print(sig(app,1))
cat("replicate (weights):"); print(sig(tt)); cat("plain limma:"); print(sig(t0))
# D: sensitivity - adjust sex + dataset
des2 <- model.matrix(~g + sex + dataset, data=meta); f2 <- eBayes(lmFit(E,des2)); t2 <- topTable(f2, coef=2, number=Inf, sort.by="none")
cat("adjusted for sex+dataset (plain):"); print(sig(t2)); cat("padj<0.05 any LFC: unadjusted",sum(t0$adj.P.Val<0.05)," adjusted",sum(t2$adj.P.Val<0.05)," of",nrow(t0),"\n")
cat("pi: fraction adjP<0.05 in app:", mean(app$adj.P.Val<0.05),"\n")
# Welch t on top 5
for(gn in head(app$gene,5)){w<-t.test(E[gn,g=="RA"],E[gn,g=="HC"]); cat(gn," welch t=",round(w$statistic,3)," p=",signif(w$p.value,3)," app t=",round(app$t[app$gene==gn],3),"\n")}
write.csv(data.frame(gene=app$gene, app_logFC=app$logFC, indep_meandiff=md[m], limma_aw_logFC=tt$logFC[m], app_adjP=app$adj.P.Val, limma_aw_adjP=tt$adj.P.Val[m], adjP_sex_dataset_adjusted=t2$adj.P.Val[m]), "raw_outputs/V010_dge_independent_check.csv", row.names=FALSE)
