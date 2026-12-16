# V157: like-for-like check of Tao et al. 2021 (doi:10.1002/art.41516) on the files uploaded in T154.
# Per drug, responder (good+moderate) vs non-responder, PBMC RNA-seq; DEGs at nominal P<0.05; random forest.
# Design A: DEGs selected on all samples, then cross-validation (selection outside CV).
# Design B: DEGs selected inside each training fold (nested).
suppressMessages({library(edgeR); library(limma); library(ranger)})
d <- "test_inputs/multiomics/"
cn <- as.matrix(read.csv(paste0(d,"gse138746_pbmc_rnaseq_counts.csv"), row.names=1, check.names=FALSE))
me <- as.matrix(read.csv(paste0(d,"gse138653_methylation_beta_top2000.csv"), row.names=1, check.names=FALSE))
md <- read.csv(paste0(d,"gse138747_sample_metadata.csv"), row.names=1)
md$resp <- factor(ifelse(md$response=="NoResponse","NR","R"), levels=c("NR","R"))
cat("samples RNA", ncol(cn), " meth", ncol(me), "\n"); print(table(md[colnames(cn),"drug"], md[colnames(cn),"resp"]))
deg <- function(E, y) { f <- eBayes(lmFit(E, model.matrix(~y)), trend=TRUE); topTable(f, coef=2, number=Inf, sort.by="none") }
cvrf <- function(E, y, nested, reps=10, k=5) {
  acc <- c(); nf <- c()
  for (r in 1:reps) { set.seed(100+r); fold <- integer(length(y)); for (l in levels(y)) { i <- which(y==l); fold[i] <- sample(rep(1:k, length.out=length(i))) }
    pred <- factor(rep(NA,length(y)), levels=levels(y))
    sel_all <- if (!nested) which(deg(E,y)$P.Value < 0.05)
    for (j in 1:k) { tr <- fold!=j; sel <- if (nested) which(deg(E[,tr],y[tr])$P.Value < 0.05) else sel_all
      if (length(sel) < 2) sel <- order(deg(E[,tr],y[tr])$P.Value)[1:20]; nf <- c(nf,length(sel))
      m <- ranger(x=t(E[sel,tr]), y=y[tr], num.trees=500, seed=r*10+j); pred[!tr] <- predict(m, t(E[sel,!tr,drop=FALSE]))$predictions }
    acc <- c(acc, mean(pred==y)) }
  c(mean_acc=mean(acc), sd=sd(acc), mean_n_features=mean(nf)) }
res <- list(); degs <- list()
for (dr in c("Adalimumab","Etanercept")) {
  s <- rownames(md)[md$drug==dr & rownames(md) %in% colnames(cn)]; y <- md[s,"resp"]
  dge <- DGEList(cn[,s]); keep <- filterByExpr(dge, group=y); dge <- calcNormFactors(dge[keep,,keep.lib.sizes=FALSE]); E <- cpm(dge, log=TRUE, prior.count=2)
  tt <- deg(E,y); degs[[dr]] <- tt
  cat("\n==", dr, " n", length(s), " NR/R", paste(table(y),collapse="/"), " genes tested", nrow(E), "\n")
  cat("DEG nominal P<0.05:", sum(tt$P.Value<0.05), "  FDR<0.05:", sum(tt$adj.P.Val<0.05), "  min FDR:", signif(min(tt$adj.P.Val),3), "  expected by chance at P<0.05:", round(0.05*nrow(E)), "\n")
  a <- cvrf(E,y,FALSE); b <- cvrf(E,y,TRUE)
  cat("RF accuracy, selection outside CV:", round(a,3), "\nRF accuracy, selection nested in CV:", round(b,3), "\nmajority-class accuracy:", round(max(table(y))/length(y),3), "\n")
  res[[dr]] <- data.frame(drug=dr, layer="PBMC RNA", n=length(s), NR=sum(y=="NR"), R=sum(y=="R"), genes_tested=nrow(E), deg_p05=sum(tt$P.Value<0.05), deg_fdr05=sum(tt$adj.P.Val<0.05),
    acc_selection_outside_cv=a[1], acc_nested=b[1], sd_nested=b[2], majority=max(table(y))/length(y))
  # methylation: only the 2,000 most variable CpGs were uploaded -> indicative only
  sm <- intersect(s, colnames(me)); ym <- md[sm,"resp"]; B <- pmin(pmax(me[,sm],0.001),0.999); M <- log2(B/(1-B)); tm <- deg(M,ym); sig <- tm$P.Value<0.05
  cat("Methylation (top-2000 variable CpGs only): nominal DMPs", sum(sig), " hypermethylated in responders:", sum(sig & tm$logFC>0), sprintf("(%.1f%%)", 100*mean(tm$logFC[sig]>0)), " FDR<0.05:", sum(tm$adj.P.Val<0.05), "\n")
  am <- cvrf(M,ym,FALSE); bm <- cvrf(M,ym,TRUE); cat("RF methylation accuracy outside-CV:", round(am[1],3), " nested:", round(bm[1],3), "\n")
  res[[paste(dr,"m")]] <- data.frame(drug=dr, layer="PBMC DNAm top-2000 CpGs", n=length(sm), NR=sum(ym=="NR"), R=sum(ym=="R"), genes_tested=nrow(M), deg_p05=sum(sig), deg_fdr05=sum(tm$adj.P.Val<0.05),
    acc_selection_outside_cv=am[1], acc_nested=bm[1], sd_nested=bm[2], majority=max(table(ym))/length(ym))
}
ga <- rownames(degs[[1]])[degs[[1]]$P.Value<0.05]; ge <- rownames(degs[[2]])[degs[[2]]$P.Value<0.05]; ov <- intersect(ga,ge)
cat("\nDEG overlap ADA/ETN:", length(ov), "of", length(union(ga,ge)), sprintf("(%.1f%%)", 100*length(ov)/length(union(ga,ge))), " same direction:", sum(sign(degs[[1]][ov,"logFC"])==sign(degs[[2]][ov,"logFC"])), "\n")
for (g in c("TNF","RFX2","IRF8","TAF1","FOXO4","TAF11","TRAF6")) for (dr in names(degs)) if (g %in% rownames(degs[[dr]])) cat(g, dr, "logFC", round(degs[[dr]][g,"logFC"],3), "P", signif(degs[[dr]][g,"P.Value"],3), "\n")
write.csv(do.call(rbind,res), "raw_outputs/V157_tao2021_like_for_like.csv", row.names=FALSE)
# named genes from the paper (Ensembl -> symbol)
suppressMessages(library(org.Hs.eg.db)); ens <- suppressMessages(mapIds(org.Hs.eg.db, c("TNF","RFX2","IRF8","TAF1","FOXO4","TAF11","TRAF6"), "ENSEMBL", "SYMBOL"))
ng <- do.call(rbind, lapply(names(ens), function(g) do.call(rbind, lapply(names(degs), function(dr) if (ens[g] %in% rownames(degs[[dr]])) data.frame(gene=g, drug=dr, logFC_R_vs_NR=round(degs[[dr]][ens[g],"logFC"],3), P=signif(degs[[dr]][ens[g],"P.Value"],3))))))
print(ng, row.names=FALSE); write.csv(ng, "raw_outputs/V157_tao2021_named_genes.csv", row.names=FALSE)
