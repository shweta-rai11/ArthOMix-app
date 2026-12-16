set.seed(42)
base <- "/Users/swetarai/ArthOMix/ArthOMix/data/preloaded/transcriptomics/processed"
E <- as.matrix(readRDS(file.path(base,"combined_expr_batchcorrected.rds"))); meta <- read.csv(file.path(base,"combined_meta.csv")); meta <- meta[match(colnames(E),meta$sample),]
k <- meta$dataset=="GSE93272"; E <- E[,k]; meta <- meta[k,c("sample","group","sex","age")]
v <- order(apply(E,1,var),decreasing=TRUE)[1:3000]; E <- round(E[v,],4)
out <- "test_inputs"
w <- function(m,f) write.csv(data.frame(gene=rownames(m),m,check.names=FALSE),file.path(out,f),row.names=FALSE)
w(E,"U1_valid_expr.csv"); write.csv(meta,file.path(out,"U1_valid_meta.csv"),row.names=FALSE)
E2 <- E; E2[sample(length(E2), round(0.02*length(E2)))] <- NA; w(E2,"U2_missing2pct_expr.csv")
E3 <- rbind(E, E[1:25,]+0.5); w(E3,"U3_duplicate_genes_expr.csv")
m4 <- meta; m4$sample[1:10] <- paste0("WRONG_",1:10); write.csv(m4,file.path(out,"U4_meta_10_mismatched_ids.csv"),row.names=FALSE)
m5 <- meta; names(m5) <- c("ID ","Disease Status","Gender","Age (y)"); write.csv(m5,file.path(out,"U5_meta_odd_colnames.csv"),row.names=FALSE)
E6 <- E; mode(E6) <- "character"; E6[5,3] <- "abc"; E6[9,7] <- "N/A"; w(E6,"U6_nonnumeric_cells_expr.csv")
w(round(2^E[,1:20]),"U7_rawlike_unlogged_expr.csv"); write.csv(meta[1:20,],file.path(out,"U7_meta.csv"),row.names=FALSE)
m8 <- meta; m8$sex[sample(nrow(m8),15)] <- NA; m8$group[m8$group=="HC"][1:3] <- "control"; write.csv(m8,file.path(out,"U8_meta_missing_sex_mixed_labels.csv"),row.names=FALSE)
writeLines("this is not a csv file at all\n\x01\x02", file.path(out,"U9_garbage.csv"))
write.csv(t(E[1:50,]), file.path(out,"U10_transposed_expr.csv"))
print(table(meta$group,meta$sex)); print(dim(E)); print(file.info(list.files(out,full.names=TRUE))[, "size",drop=FALSE])
