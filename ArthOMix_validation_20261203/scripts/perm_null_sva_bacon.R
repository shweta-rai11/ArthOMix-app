# Label-permutation null for the app's "SVA + limma + bacon" DMP pipeline (reproduced exactly in verify_dmp2.R)
suppressMessages({library(limma); library(sva); library(bacon)})
b <- as.matrix(read.csv("test_inputs/M1_gse71841_beta_top20000.csv", row.names=1, check.names=FALSE))
me <- read.csv("test_inputs/M1_gse71841_meta.csv"); me <- me[match(colnames(b), me$sample),]
bb <- pmin(pmax(b,1e-6),1-1e-6); M <- log2(bb/(1-bb))
run <- function(g) { g <- factor(g, levels=c("HC","RA")); mod1 <- model.matrix(~g); mod0 <- model.matrix(~1, data=data.frame(g))
  sv <- tryCatch(suppressMessages(sva::sva(M, mod1, mod0, method="irw")), error=function(e) NULL); capture.output(NULL)
  X <- if (!is.null(sv) && sv$n.sv>0) cbind(mod1, sv$sv) else mod1
  tt <- limma::topTable(eBayes(lmFit(M, X)), coef=2, number=Inf, sort.by="none")
  lam <- median(qchisq(tt$P.Value,1,lower.tail=FALSE))/qchisq(.5,1)
  bc <- bacon::bacon(teststatistics=tt$t, verbose=FALSE); p <- as.numeric(bacon::pval(bc))
  c(n_sv=if(is.null(sv)) 0 else sv$n.sv, lambda=lam, infl=bacon::inflation(bc), plain_sig=sum(tt$adj.P.Val<0.05), bacon_sig=sum(p.adjust(p,"BH")<0.05)) }
set.seed(99); perms <- lapply(1:20, function(i){ g <- me$group; for (s in unique(me$sex)) { j <- which(me$sex==s); g[j] <- sample(g[j]) }; g })  # all permutations drawn BEFORE any model call (sva/bacon reset the RNG)
cat("distinct permutations:", length(unique(sapply(perms, paste, collapse=""))), "\n")
res <- t(sapply(perms, function(g){ invisible(capture.output(r <- run(g))); r }))
invisible(capture.output(obs <- run(me$group)))
out <- rbind(observed=obs, res); rownames(out)[-1] <- paste0("perm", 1:20); write.csv(round(out,4), "raw_outputs/V121_permutation_null_sva_bacon.csv")
print(round(out,3)); cat("permutations with >=1 bacon-significant CpG:", sum(res[,"bacon_sig"]>0), "of 20; median", median(res[,"bacon_sig"]), " max", max(res[,"bacon_sig"]), "\n")
