suppressMessages(library(data.table))
d <- "/Users/swetarai/ArthOMix/ArthOMix/data/examples/methylomics_upload"
m <- read.csv(file.path(d,"gse71841_sample_metadata.csv")); print(table(m$group,m$sex))
x <- fread(file.path(d,"gse71841_expression_matrix.csv")); cat("dim",dim(x),"\n")
M <- as.matrix(x[,-1]); rownames(M) <- x[[1]]; cat("range",range(M,na.rm=TRUE)," NA",sum(is.na(M)),"\n")
ok <- complete.cases(M); v <- apply(M[ok,],1,var); keep <- names(sort(v,decreasing=TRUE))[1:20000]
S <- round(M[keep,],4); fwrite(data.table(probe=rownames(S),S),"test_inputs/M1_gse71841_beta_top20000.csv"); write.csv(m,"test_inputs/M1_gse71841_meta.csv",row.names=FALSE)
cat(file.info("test_inputs/M1_gse71841_beta_top20000.csv")$size/1e6,"MB\n")
