suppressMessages(library(limma))
for(tag in c("U1_valid","U2_missing2pct")){ x<-read.csv(sprintf("test_inputs/%s_expr.csv",tag),check.names=FALSE); E<-as.matrix(x[,-1]); rownames(E)<-x[[1]]; meta<-read.csv("test_inputs/U1_valid_meta.csv"); meta<-meta[match(colnames(E),meta$sample),]
 g<-factor(meta$group,levels=c("HC","RA")); des<-model.matrix(~0+g); colnames(des)<-c("HC","RA"); aw<-arrayWeights(E,des)
 tt<-topTable(eBayes(contrasts.fit(lmFit(E,des,weights=aw),makeContrasts(RA-HC,levels=des))),number=Inf,sort.by="none")
 app<-read.csv(sprintf("raw_outputs/T08%d_upload_%s_dge.csv",ifelse(tag=="U1_valid",0,1),sub("_valid|2pct","",tag))); m<-match(app$gene,rownames(tt))
 cat(tag,": app sig",sum(app$significant)," replicate sig",sum(tt$adj.P.Val<0.05&abs(tt$logFC)>0.5)," max|dlogFC|",signif(max(abs(app$logFC-tt$logFC[m]),na.rm=TRUE),3)," max|dadjP|",signif(max(abs(app$adj.P.Val-tt$adj.P.Val[m]),na.rm=TRUE),3)," rows",nrow(app),"\n")}
