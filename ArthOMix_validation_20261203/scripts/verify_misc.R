suppressMessages({library(limma)})
base <- "/Users/swetarai/ArthOMix/ArthOMix/data/preloaded/transcriptomics"
E <- as.matrix(readRDS(file.path(base,"processed/combined_expr_batchcorrected.rds"))); meta <- read.csv(file.path(base,"processed/combined_meta.csv")); meta <- meta[match(colnames(E),meta$sample),]
cat("== 1. Sex interaction model\n")
grp <- factor(meta$group,levels=c("HC","RA")); sx <- factor(meta$sex,levels=c("F","M"))
des <- model.matrix(~grp*sx); app <- read.csv("raw_outputs/T013_tx_sex_interaction.csv")
for(w in c(FALSE,TRUE)){ fit <- if(w) lmFit(E,des,weights=arrayWeights(E,des)) else lmFit(E,des); fit<-eBayes(fit)
 tt <- topTable(fit,coef="grpRA:sxM",number=Inf,sort.by="none"); m<-match(app$gene,rownames(tt))
 cat(" arrayWeights=",w," n sig interaction:",sum(tt$adj.P.Val<0.05)," max|dlogFC| vs app:",signif(max(abs(tt$logFC[m]-app$logFC)),3)," max|dadjP|:",signif(max(abs(tt$adj.P.Val[m]-app$adj.P.Val)),3),"\n")
 if(isTRUE(all.equal(tt$logFC[m],app$logFC,tolerance=1e-8))){ cat("   within F:",sum(topTable(fit,coef="grpRA",number=Inf)$adj.P.Val<0.05)); c2<-contrasts.fit(fit,cbind(M=c(0,1,0,1))); cat("  within M:",sum(topTable(eBayes(c2),number=Inf)$adj.P.Val<0.05)); cat("  sex in HC:",sum(topTable(fit,coef="sxM",number=Inf)$adj.P.Val<0.05),"\n")}}
cat(" app file sig count:",sum(app$significant),"\n")
cat("== 2. Candidate overlap\n")
ma <- read.csv(file.path(base,"results/tables/WGCNA_05_gene_module_assignment.csv")); print(head(ma,2)); mc <- names(ma)[grepl("module|color",names(ma),ignore.case=TRUE)][1]
bg <- ma[[1]][ma[[mc]] %in% c("brown","yellow")]; cat(" brown+yellow genes:",length(bg),"\n")
for(s in c("female","male")){ d<-read.csv(sprintf("raw_outputs/T01%d_tx_dge_%s.csv",ifelse(s=="female",1,2),s)); sg<-d$gene[d$significant]; ov<-intersect(sg,bg); ca<-read.csv(sprintf("raw_outputs/T030_tx_candidates_%s.csv",s))
 cat(" ",s,": DEG",length(sg)," overlap",length(ov)," app candidates",nrow(ca)," identical set:",setequal(ov,ca$gene)," hypergeom p:",signif(phyper(length(ov)-1,length(bg),nrow(d)-length(bg),length(sg),lower.tail=FALSE),3),"\n")}
u<-read.csv("raw_outputs/T030_tx_candidates_final_union.csv"); cat("  union rows:",nrow(u),"\n")
cat("== 3. Enrichment hypergeometric GO:0071222 8/65 vs 189/13904: p=",signif(phyper(7,189,13904-189,65,lower.tail=FALSE),4)," (app 2.617e-06)\n")
cat("== 4. HMGB2 single-gene AUC (RA vs HC, n=183)\n")
x<-E["HMGB2",]; y<-meta$group=="RA"; auc<-(mean(rank(x)[y])-(sum(y)+1)/2)/sum(!y); cat(" AUC (Mann-Whitney):",round(auc,4)," (app 0.879)\n")
thr<-9.835; cat(" at thr 9.835: TP",sum(x>=thr&y)," FN",sum(x<thr&y)," FP",sum(x>=thr&!y)," TN",sum(x<thr&!y),"  (app 83/20/15/65)\n")
cat(" female external-type check: per-gene train AUC not reproducible without the app's split (seed 1234) - skipped\n")
cat("== 5. MR IVW for LPCAT2 from bundled harmonised instruments\n")
mr <- tryCatch(readRDS(file.path(base,"processed/new/MR_primary_objects.rds")),error=function(e)NULL)
if(!is.null(mr)){ cat(" object names:",paste(head(names(mr),10),collapse=","),"\n"); h<-NULL; for(n in names(mr)) if(is.data.frame(mr[[n]]) && any(grepl("beta.outcome",names(mr[[n]])))) {h<-mr[[n]]; cat(" using",n,"\n"); break}
 if(!is.null(h)){ gcol<-names(h)[sapply(h,function(c) any(c=="LPCAT2",na.rm=TRUE))][1]; d<-h[which(h[[gcol]]=="LPCAT2"),]; if("mr_keep"%in%names(d)) d<-d[d$mr_keep,]; print(d[,intersect(c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome"),names(d))])
  bx<-d$beta.exposure; by<-d$beta.outcome; sy<-d$se.outcome; f<-summary(lm(by~0+bx,weights=1/sy^2)); b<-f$coef[1,1]; se<-f$coef[1,2]/min(1,f$sigma); cat(" IVW (fixed/multiplicative as TwoSampleMR): b=",round(b,4)," se=",round(se,4)," p=",signif(2*pnorm(-abs(b/se)),3),"  (app 0.0923, 0.0248, 1.94e-4)\n")
  wr<-by/bx; cat(" Wald ratios:",round(wr,4),"\n") } }
