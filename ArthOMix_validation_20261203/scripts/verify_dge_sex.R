suppressMessages(library(limma))
base <- "/Users/swetarai/ArthOMix/ArthOMix/data/preloaded/transcriptomics/processed"
E <- as.matrix(readRDS(file.path(base,"combined_expr_batchcorrected.rds"))); meta <- read.csv(file.path(base,"combined_meta.csv")); meta <- meta[match(colnames(E),meta$sample),]
print(ftable(table(meta$sex,meta$dataset,meta$group))); print(ftable(table(meta$sex,meta$batch_full,meta$group)))
sig <- function(t,l=0.5) c(n=sum(t$adj.P.Val<0.05 & abs(t$logFC)>l), up=sum(t$adj.P.Val<0.05 & t$logFC>l), down=sum(t$adj.P.Val<0.05 & t$logFC< -l), anyLFC=sum(t$adj.P.Val<0.05))
for(s in c("F","M")){ k<-meta$sex==s; e<-E[,k]; m<-meta[k,]; g<-factor(m$group,levels=c("HC","RA"))
 des<-model.matrix(~0+g); colnames(des)<-c("HC","RA"); aw<-arrayWeights(e,des)
 tt<-topTable(eBayes(contrasts.fit(lmFit(e,des,weights=aw),makeContrasts(RA-HC,levels=des))),number=Inf,sort.by="none")
 app<-read.csv(sprintf("raw_outputs/T01%d_tx_dge_%s.csv", ifelse(s=="F",1,2), ifelse(s=="F","female","male"))); mm<-match(app$gene,rownames(e))
 cat(s,": app sig",sum(app$significant),"up",sum(app$direction=="Up"),"down",sum(app$direction=="Down")," | max|dlogFC|",max(abs(app$logFC-tt$logFC[mm]))," max|dadjP|",max(abs(app$adj.P.Val-tt$adj.P.Val[mm])),"\n")
 cat("  replicate:"); print(sig(tt))
 t0<-topTable(eBayes(contrasts.fit(lmFit(e,des),makeContrasts(RA-HC,levels=des))),number=Inf,sort.by="none"); cat("  no array weights:"); print(sig(t0))
 d2<-model.matrix(~g+dataset,data=m); t2<-topTable(eBayes(lmFit(e,d2)),coef=2,number=Inf,sort.by="none"); cat("  + dataset covariate:"); print(sig(t2))
 cat("  array weights range:",round(range(aw),2),"\n")
 # permutation null: shuffle group within dataset, count sig
 set.seed(1); pn<-replicate(20,{gp<-g; for(d in unique(m$dataset)){i<-which(m$dataset==d); gp[i]<-sample(g[i])}; dp<-model.matrix(~0+gp); colnames(dp)<-c("HC","RA"); tp<-topTable(eBayes(contrasts.fit(lmFit(e,dp),makeContrasts(RA-HC,levels=dp))),number=Inf); sum(tp$adj.P.Val<0.05)}); cat("  permuted-label (within dataset) #adjP<0.05, 20 perms: median",median(pn)," max",max(pn),"\n")
}
