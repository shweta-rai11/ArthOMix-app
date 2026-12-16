suppressMessages(library(mixOmics))
d <- "test_inputs/multiomics/"
cn <- read.csv(paste0(d,"gse138746_pbmc_rnaseq_counts.csv"), row.names=1, check.names=FALSE)
me <- read.csv(paste0(d,"gse138653_methylation_beta_top2000.csv"), row.names=1, check.names=FALSE)
md <- read.csv(paste0(d,"gse138747_sample_metadata.csv"), row.names=1)
ex <- log2(as.matrix(cn)+1); v <- apply(ex,1,var); ex <- ex[order(-v)[1:2000],]
ids <- intersect(colnames(ex), colnames(me)); X <- list(D1=t(ex[,ids]), D2=t(as.matrix(me)[,ids])); Y <- factor(md[ids,"response"])
print(table(Y)); design <- matrix(0.1,2,2,dimnames=list(names(X),names(X))); diag(design) <- 0
set.seed(1); full <- block.plsda(X,Y,ncomp=3,design=design); pf <- perf(full,validation="Mfold",folds=5,nrepeat=5,progressBar=FALSE)
print(pf$choice.ncomp$WeightedVote); print(round(pf$WeightedVote.error.rate$max.dist,3))
for (nc in 1:3) { kx <- list(D1=c(20,10,10)[1:nc], D2=c(20,10,10)[1:nc]); fit <- block.splsda(X,Y,ncomp=nc,keepX=kx,design=design); set.seed(1); p <- perf(fit,validation="Mfold",folds=5,nrepeat=5,progressBar=FALSE); cat("ncomp",nc,"\n"); print(round(p$WeightedVote.error.rate$max.dist[c("Overall.ER","Overall.BER"),,drop=FALSE],3)) }
cat("chance BER for 3 classes = 0.667; majority-class error =", round(1-max(table(Y))/length(Y),3), "\n")
