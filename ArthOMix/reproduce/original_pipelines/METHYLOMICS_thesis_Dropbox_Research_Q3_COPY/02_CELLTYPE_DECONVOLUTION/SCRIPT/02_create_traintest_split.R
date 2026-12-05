#!/usr/bin/env Rscript
# 02_create_traintest_split.R -- creates the stratified 70/30 train/internal-
source(file.path(Sys.getenv("METH_ROOT", getwd()), "UTILITIES", "SCRIPT", "config.R"))
suppressMessages({ library(data.table); library(caret) })
set.seed(PARAM$seed)
log <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n")

log("loading pheno_celltype.rds")
pheno <- readRDS(F$pheno_celltype_rds)
n0 <- nrow(pheno)
pheno <- pheno[!is.na(smoking) & !(smoking %in% c("", "na", "NA", "N/A", "n/a"))]
log(sprintf("dropped %d sample(s) with unresolved smoking status (%d -> %d)", n0 - nrow(pheno), n0, nrow(pheno)))
pheno[, group := factor(group, levels = c("Control", "RA"))]

make_split <- function(sex_lvl, split_file) {
  ph <- droplevels(pheno[sex == sex_lvl])
  set.seed(PARAM$seed)
  train_pos <- createDataPartition(ph$group, p = 0.70, list = FALSE)
  split_dt <- data.table(gsm = ph$gsm, fold = "test")
  split_dt[train_pos, fold := "train"]
  saveRDS(split_dt, split_file)
  log(sprintf("sex=%s: n=%d | train=%d (%s) | test=%d (%s) -> %s",
              sex_lvl, nrow(ph),
              sum(split_dt$fold == "train"),
              paste(names(table(ph$group[train_pos])), table(ph$group[train_pos]), sep = "=", collapse = ", "),
              sum(split_dt$fold == "test"),
              paste(names(table(ph$group[-train_pos])), table(ph$group[-train_pos]), sep = "=", collapse = ", "),
              split_file))
}
make_split("F", F$split_female_rds)
make_split("M", F$split_male_rds)
log("DONE")
