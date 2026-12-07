#!/usr/bin/env Rscript
## cs4_multiomics.R
## Case study 4: ArthOMix Multi-Omics module on GSE117931 (SSc vs normal controls, PBMC; matched expression + methylation).
## Every statistic below is produced by the app's own functions (current working tree), called in the order the
## Shiny module calls them, with the module's shipped default inputs. No Shiny app is started.
##
## Usage:  Rscript cs4_multiomics.R > cs4_multiomics.log 2>&1
## Env:    ARTHOMIX_ROOT (app root), CS4_OUT_DIR (output dir), CS4_CAP_SEC (wall-clock cap per DIABLO run, default 1200)

APP_ROOT <- Sys.getenv("ARTHOMIX_ROOT", getwd())
OUT_DIR  <- Sys.getenv("CS4_OUT_DIR", "reproduce/case_studies/output")
CAP_SEC  <- as.numeric(Sys.getenv("CS4_CAP_SEC", "1200"))
setwd(APP_ROOT)
out <- function(f) file.path(OUT_DIR, f)
hdr <- function(...) cat("\n", strrep("=", 100), "\n", sprintf(...), "\n", strrep("=", 100), "\n", sep = "")
kv  <- function(k, v) cat(sprintf("  %-46s %s\n", paste0(k, ":"), paste(v, collapse = ", ")))
T_START <- Sys.time()

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

## ---------------------------------------------------------------------------------------------------------
## 0. Load the app's functions WITHOUT sourcing global.R / data_paths.R
##    (data_paths.R creates and prunes data/.cache inside the repo, and global.R loads ~40 packages).
##    - from global.R: only the named top-level definitions below are evaluated (taken from the parsed file, unchanged)
##    - every file under R/multiomics/ is sourced in the same sorted order R/0_load_omics_modules.R uses
## ---------------------------------------------------------------------------------------------------------
hdr("0. Loading app code from %s", APP_ROOT)
git_head <- tryCatch(system("git rev-parse HEAD", intern = TRUE), error = function(e) NA)
git_branch <- tryCatch(system("git rev-parse --abbrev-ref HEAD", intern = TRUE), error = function(e) NA)
git_dirty <- tryCatch(system("git status --porcelain -- R/multiomics global.R", intern = TRUE), error = function(e) character(0))
kv("git HEAD", git_head); kv("git branch", git_branch)
kv("uncommitted changes under R/multiomics or global.R", if (length(git_dirty) == 0) "none" else git_dirty)

g_exprs <- parse("global.R", keep.source = FALSE)
want_global <- c("%||%", "ARTHOMIX_EXCEL_DATE_GENE_MAP", "repair_excel_date_gene_symbols", "safe_read_rds",
                 "ARTHOMIX_ASYNC_AVAILABLE", "MULTI_MOFA_AVAILABLE", "MULTI_DIABLO_LIVE_AVAILABLE", "MULTI_SNF_LIVE_AVAILABLE")
for (e in g_exprs) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && as.character(e[[2]]) %in% want_global) eval(e, globalenv())
}
kv("taken from global.R", want_global)
multi_files <- sort(list.files(file.path("R", "multiomics"), pattern = "\\.[rR]$", full.names = TRUE, recursive = TRUE))
for (f in multi_files) source(f, local = FALSE)
## Shared helpers used by the Multi-Omics readers (repair_excel_date_gene_symbols() moved here from global.R on 4 Dec 2026).
source(file.path("R", "shared_data_helpers.R"), local = FALSE)
kv("sourced files under R/multiomics", length(multi_files))
cat(paste0("    ", multi_files, collapse = "\n"), "\n")
kv("ARTHOMIX_ASYNC_AVAILABLE (future + promises installed)", ARTHOMIX_ASYNC_AVAILABLE)

## Finds `name <- <rhs>` anywhere inside a parsed module file (used for closures defined inside moduleServer()).
find_assign <- function(exprs, name) {
  found <- NULL
  walk <- function(e) {
    if (!is.null(found) || !is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("<-")) && length(e) == 3 && is.name(e[[2]]) && identical(as.character(e[[2]]), name)) { found <<- e; return(invisible()) }
    for (i in seq_along(e)) if (is.call(e[[i]])) walk(e[[i]])
  }
  for (e in exprs) walk(e)
  if (is.null(found)) stop(sprintf("'%s' not found in module source - the app code has changed.", name))
  found
}
bio_src <- parse(file.path("R", "multiomics", "05_Biomarker_Discovery", "mod_multi_biomarker.R"), keep.source = FALSE)
snf_src <- parse(file.path("R", "multiomics", "04_SNF_Clustering", "mod_multi_stratification.R"), keep.source = FALSE)
## mb_run_analysis(): the function the "Run analysis" button invokes (hold-out split -> DIABLO -> CV ROC -> hold-out scoring)
eval(find_assign(bio_src, "mb_run_analysis"), globalenv())
cat("\n  mb_run_analysis as defined in mod_multi_biomarker.R:\n"); print(mb_run_analysis)
## mb_params / sc_params: reactive(list(...)) that turn UI inputs into the parameter list; the inner list() is evaluated
## against a plain list of the UI default values.
mb_params_expr <- find_assign(bio_src, "mb_params")[[3]][[2]]
sc_params_expr <- find_assign(snf_src, "sc_params")[[3]][[2]]

## ---------------------------------------------------------------------------------------------------------
## 1. Dataset Workspace: Upload Dataset -> Validate Datasets
## ---------------------------------------------------------------------------------------------------------
hdr("1. Dataset Workspace - upload + validate")
DDIR <- file.path("data", "examples", "multiomics_upload", "geo_multiomics")
FILES <- list(exp = file.path(DDIR, "GSE117931_exp.csv"), meth = file.path(DDIR, "GSE117931_meth.csv"), sample = file.path(DDIR, "GSE117931_sample.csv"))
for (nm in names(FILES)) kv(sprintf("md5 %s", basename(FILES[[nm]])), unname(tools::md5sum(FILES[[nm]])))

## Upload block defaults (mo_block_ui): Dataset 1 = "rnaseq", Dataset 2 = "methylation"; labels "Dataset 1"/"Dataset 2".
blocks <- list(list(label = "Dataset 1", type = "rnaseq", path = FILES$exp), list(label = "Dataset 2", type = "methylation", path = FILES$meth))
mats <- list(); validations <- list(); otypes <- list()
for (b in blocks) {
  ## file-input observer: orientation is auto-detected from the first 200 rows and pre-selects the radio button
  df200 <- as.data.frame(data.table::fread(b$path, showProgress = FALSE, nrows = 200))
  total_rows <- nrow(data.table::fread(b$path, select = 1L, showProgress = FALSE))
  orient <- multi_live_detect_orientation(df200, total_rows = total_rows)
  shape <- multi_live_detect_table_shape(df200)
  res <- multi_live_read_matrix(b$path, orientation = orient$suggested, filename = basename(b$path))
  if (!isTRUE(res$ok)) stop(sprintf("%s: app could not read the file: %s", b$label, res$error))
  det <- multi_live_detect_omics_type(res$mat)
  mismatch <- identical(det$detected, "unclassifiable") || (identical(b$type, "rnaseq") && identical(det$detected, "methylation")) || (identical(b$type, "methylation") && identical(det$detected, "rnaseq"))
  cat(sprintf("\n  [%s] %s (declared type: %s)\n", b$label, basename(b$path), b$type))
  kv("orientation detected", sprintf("%s (confident = %s)", orient$suggested, orient$confident)); kv("table shape", shape$shape)
  kv("matrix (samples x features)", dim(res$mat)); kv("values coerced to NA", res$n_coerced_na); kv("Excel-date gene IDs repaired", res$excel_date_fix$n_fixed)
  kv("omics type detected", sprintf("%s | %s", det$detected, det$reason)); kv("rejected by structural check", mismatch)
  if (mismatch) stop(sprintf("%s would be REJECTED by the app's omics-type check.", b$label))
  mats[[b$label]] <- res$mat; otypes[[b$label]] <- b$type
  validations[[b$label]] <- multi_live_validate_matrix(res$mat, layer_label = b$label)
  kv("value range", signif(range(res$mat, na.rm = TRUE), 6))
}
qc_tbl <- multi_live_qc_summary_table(validations); cat("\n"); print(qc_tbl, row.names = FALSE)
meta <- mo_read_meta_file(list(datapath = FILES$sample))   # per-dataset optional metadata upload (first column = sample ID)
kv("metadata rows x cols", dim(meta)); kv("metadata columns", colnames(meta))

## ---------------------------------------------------------------------------------------------------------
## 2. Sample Matching (default method "exact") + same-patient gate + compatibility
## ---------------------------------------------------------------------------------------------------------
hdr("2. Sample matching, same-patient gate")
ov <- multi_live_sample_overlap(mats); ov$dropped <- list()
sp <- multi_live_same_patient_check(ov, dropped = ov$dropped)
compat <- multi_dataset_compatibility(validations, ov, has_metadata = !is.null(meta), same_patient = sp)
kv("samples per layer", sprintf("%s = %d", names(ov$per_layer), ov$per_layer)); kv("matched across all layers (n_shared)", ov$n_shared)
kv("ambiguous IDs", ov$n_ambiguous); kv("layer-only IDs", vapply(ov$layer_only, length, integer(1)))
kv("same-patient gate ok", sp$ok); kv("same-patient gate category", sp$category); kv("n_patients", sp$n_patients %||% NA)
kv("compatibility overall label", compat$overall_label)
if (!isTRUE(sp$ok)) stop(sprintf("Same-patient gate FAILED: %s %s", sp$message, sp$detail))
grp_sex <- function(ids) { m <- meta[ids, , drop = FALSE]; as.data.frame(table(group = m$group, sex = m$sex), stringsAsFactors = FALSE) }
counts_before <- do.call(rbind, c(list(cbind(stage = "metadata sheet (all rows)", grp_sex(rownames(meta)))),
                                  lapply(names(mats), function(nm) cbind(stage = sprintf("before matching: %s", nm), grp_sex(intersect(rownames(mats[[nm]]), rownames(meta)))))))
counts_after <- cbind(stage = "after matching (shared IDs)", grp_sex(ov$shared_ids))
counts_tbl <- rbind(counts_before, counts_after); names(counts_tbl)[4] <- "n"
print(counts_tbl, row.names = FALSE)
kv("samples in matrices missing from metadata", length(setdiff(ov$shared_ids, rownames(meta))))
kv("age (matched), median [range]", sprintf("%s [%s-%s]", median(meta[ov$shared_ids, "age"]), min(meta[ov$shared_ids, "age"]), max(meta[ov$shared_ids, "age"])))

## ---------------------------------------------------------------------------------------------------------
## 3. Preprocessing tab with defaults ("Apply normalization, filtering, and scaling") -> Activate
##    defaults: missing-value handling "none" (thresholds 50%/50%), normalisation = first choice for the omics type,
##    top-N variable filter blank (keep all), then multi_live_scale() (z-score per feature); scaled matrices are activated.
## ---------------------------------------------------------------------------------------------------------
hdr("3. Workspace preprocessing (defaults)")
inp_ws <- list(impute_method = "none", max_sample_missing = 50, max_feature_missing = 50)
filtered <- list(); prep_log <- list()
for (label in names(ov$mats)) {
  m <- ov$mats[[label]][ov$shared_ids, , drop = FALSE]
  imp <- multi_live_handle_missing(m, method = inp_ws$impute_method, max_sample_missing_pct = inp_ws$max_sample_missing, max_feature_missing_pct = inp_ws$max_feature_missing)
  if (!isTRUE(imp$ok)) stop(sprintf("%s: %s", label, imp$error))
  m <- imp$mat
  norm_default <- unname(MULTI_LIVE_NORM_CHOICES[[otypes[[label]]]][1])
  norm <- multi_live_normalize(m, otypes[[label]], norm_default)
  m <- norm$mat
  filtered[[label]] <- m   # top-N filter input is NA by default -> not applied
  prep_log[[label]] <- data.frame(layer = label, omics_type = otypes[[label]], n_samples = nrow(m), features_uploaded = ncol(mats[[label]]),
                                  missing_handling = inp_ws$impute_method, samples_dropped = length(imp$dropped_samples), features_dropped_missingness = length(imp$dropped_features),
                                  normalisation_default_choice = norm_default, normalisation_applied = norm$method, normalisation_note = norm$note %||% "",
                                  topN_variance_filter = "blank (keep all)", features_after_workspace = ncol(m), stringsAsFactors = FALSE)
}
scaled <- lapply(filtered, multi_live_scale)
prep_tbl <- do.call(rbind, prep_log); rownames(prep_tbl) <- NULL
print(t(prep_tbl))
for (label in names(scaled)) kv(sprintf("NA/NaN after z-scoring (%s)", label), sum(!is.finite(scaled[[label]])))
## Activate: multi_dataset$layers = scaled matrices; layer_meta carries the declared omics type
multi_dataset <- list(source = "upload", active = TRUE, layers = scaled, sample_meta = meta, overlap = ov,
                      layer_meta = stats::setNames(lapply(names(scaled), function(nm) list(omics_type = otypes[[nm]])), names(scaled)))

## ---------------------------------------------------------------------------------------------------------
## 4. Biomarker Discovery - Setup tab (blocks, outcome, variance prefilter, eligibility)
## ---------------------------------------------------------------------------------------------------------
hdr("4. Biomarker Discovery - setup")
d <- list(ok = TRUE, layers = multi_dataset$layers, sample_meta = multi_dataset$sample_meta,
          omics_type = stats::setNames(vapply(names(multi_dataset$layers), function(nm) multi_dataset$layer_meta[[nm]]$omics_type %||% "other", character(1)), names(multi_dataset$layers)))
choices <- names(d$layers)
transcript_block <- choices[d$omics_type[choices] %in% c("rnaseq", "mirna", "genomics")][1]
methyl_block <- choices[d$omics_type[choices] == "methylation"][1]
kv("Transcriptomics block (auto-guess)", transcript_block); kv("Methylomics block (auto-guess)", methyl_block)
raw_layers <- mb_select_blocks(d$layers, transcript_block, methyl_block)
val_raw <- mi_validate_dataset(raw_layers, d$sample_meta, outcome_col = NULL)
## Outcome: the selectInput default is the first Cohort-Harmonisation phenotype candidate if that sub-module was run,
## otherwise the first metadata column. The case study uses "group" (SSc vs NC).
kv("outcome default WITHOUT Cohort Harmonisation", multi_harmonisation_outcome_default(NULL, colnames(d$sample_meta)))
kv("phenotype candidates (Cohort Harmonisation)", ch_detect_candidate_columns(d$sample_meta, "phenotype"))
OUTCOME_COL <- "group"
kv("outcome column used", OUTCOME_COL)
outcome_full <- stats::setNames(d$sample_meta[[OUTCOME_COL]], rownames(d$sample_meta))
osum_raw <- mi_outcome_summary(d$sample_meta, OUTCOME_COL, val_raw$shared_ids)
classes_selected <- names(osum_raw$class_counts)   # default: all classes
eligible_ids <- intersect(val_raw$shared_ids, names(outcome_full)[!is.na(outcome_full) & as.character(outcome_full) %in% classes_selected])
max_t <- mb_default_max_features(ncol(raw_layers$Transcriptomics)); max_m <- mb_default_max_features(ncol(raw_layers$Methylomics))
final_layers <- list(Transcriptomics = mb_variance_prefilter(raw_layers$Transcriptomics[eligible_ids, , drop = FALSE], max_t),
                     Methylomics = mb_variance_prefilter(raw_layers$Methylomics[eligible_ids, , drop = FALSE], max_m))
val <- mi_validate_dataset(final_layers, NULL, outcome_col = NULL)
osum <- mi_outcome_summary(d$sample_meta, OUTCOME_COL, val$shared_ids)
elig <- mi_diablo_eligibility(val, osum)
check_tbl <- mb_data_check_table(val, osum, elig); print(check_tbl, row.names = FALSE)
kv("variance prefilter cap (Transcriptomics, Methylomics)", c(max_t, max_m))
kv("features entering DIABLO", sprintf("%s = %d", names(final_layers), vapply(final_layers, ncol, integer(1))))
kv("classes (n)", sprintf("%s = %d", names(osum$class_counts), as.integer(osum$class_counts)))
if (!isTRUE(elig$ok)) stop(sprintf("DIABLO not eligible: %s", elig$reason))

## Diagnostic (not part of the app): what the variance-ranked prefilter ranks on. The active layers were z-scored
## in the workspace, so every feature's variance is 1 up to floating-point rounding.
prefilter_diag <- do.call(rbind, lapply(names(raw_layers), function(b) {
  ws <- c(Transcriptomics = transcript_block, Methylomics = methyl_block)[[b]]
  v_scaled <- apply(raw_layers[[b]][eligible_ids, , drop = FALSE], 2, stats::var)
  v_unscaled <- apply(filtered[[ws]][eligible_ids, , drop = FALSE], 2, stats::var)
  kept <- colnames(final_layers[[b]])
  top_unscaled <- names(sort(v_unscaled, decreasing = TRUE))[seq_len(length(kept))]
  data.frame(block = b, features_before = length(v_scaled), features_kept = length(kept),
             variance_min_of_scaled_input = min(v_scaled), variance_max_of_scaled_input = max(v_scaled),
             max_abs_deviation_from_1 = max(abs(v_scaled - 1)),
             overlap_with_top_by_unscaled_variance = length(intersect(kept, top_unscaled)),
             expected_overlap_if_random = round(length(kept)^2 / length(v_scaled)), stringsAsFactors = FALSE)
}))
cat("\n  Variance-prefilter diagnostic (ranking variable = variance of the z-scored workspace matrix):\n"); print(t(prefilter_diag))

## ---------------------------------------------------------------------------------------------------------
## 5. Biomarker Discovery - Model tab defaults -> parameter list (the module's own mb_params expression)
## ---------------------------------------------------------------------------------------------------------
hdr("5. Biomarker Discovery - model defaults")
n_all <- val$n_shared; min_class_n <- min(osum$class_counts)
input_bio_default <- list(
  ncomp_auto = TRUE,                                                           # checkboxInput value = TRUE
  ncomp = max(mi_diablo_feasible_ncomp(osum$n_classes %||% 2, min_class_n)),   # numericInput default (upper bound when tuned)
  keepx_t = "20,10", keepx_m = "20,10", keepx_auto = FALSE,
  design_val = 0.1, validation_method = "mfold",
  folds = mi_diablo_feasible_folds(min_class_n), nrepeat = mi_diablo_feasible_repeats(n_all),
  distance = "automatic", scale_blocks = TRUE, seed = 1, holdout_frac = 0.2)
input_bio_manual2 <- utils::modifyList(input_bio_default, list(ncomp_auto = FALSE, ncomp = 2))
make_params <- function(inp) eval(mb_params_expr, list(input = inp), globalenv())
params_default <- make_params(input_bio_default); params_manual2 <- make_params(input_bio_manual2)
cat("  UI defaults:\n"); str(input_bio_default, give.attr = FALSE)
cat("  mb_params() for the default run:\n"); str(params_default, give.attr = FALSE)
SEED <- input_bio_default$seed

## ---------------------------------------------------------------------------------------------------------
## 6. Run. Since 4 Dec 2026 the app runs mb_run_analysis() in a separate R process (arthomix_bg_task(), R/bg_job.R),
##    where set.seed() uses R's default generator (Mersenne-Twister); tests/testthat/test-multi-bg-task-part2.R checks
##    for DIABLO that a background process gives the same result as a call in the main session. Before that date the app used future_promise(..., seed = TRUE), whose
##    worker runs under L'Ecuyer-CMRG, so the same seed gave other numbers. Both are run with identical options:
##      "sync"  = Mersenne-Twister                 [the current application path; PRIMARY]
##      "async" = future(..., seed = TRUE)          [the application path before 4 Dec 2026; kept for comparison]
##    Each run has a wall-clock cap (CAP_SEC). Config A = shipped defaults; config B = manual ncomp = 2
##    (fallback if A does not finish, and the configuration of the remembered 2026-09-08 run).
## ---------------------------------------------------------------------------------------------------------
hdr("6. DIABLO runs (cap %d s per run)", CAP_SEC)
suppressPackageStartupMessages(library(future))
new_cluster <- function(n) { cl <- parallelly::makeClusterPSOCK(n); future::plan(future::cluster, workers = cl); cl }
cl <- new_cluster(2)
launch <- function(layers, outcome, ids, params, seed, rng_path) {
  pidfile <- tempfile("cs4_pid_")
  f <- future::future({
    writeLines(as.character(Sys.getpid()), pidfile)
    rng_kind <- RNGkind()[1]; t0 <- Sys.time()
    res <- mb_run_analysis(layers, outcome, ids, params, seed)
    list(res = res, rng_kind = rng_kind, secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  }, seed = if (identical(rng_path, "async")) TRUE else NULL)
  list(future = f, pidfile = pidfile, t0 = Sys.time(), rng_path = rng_path)
}
collect <- function(jobs, cap) {
  results <- stats::setNames(vector("list", length(jobs)), names(jobs)); done <- stats::setNames(rep(FALSE, length(jobs)), names(jobs))
  killed <- FALSE
  while (!all(done)) {
    for (nm in names(jobs)[!done]) {
      j <- jobs[[nm]]; el <- as.numeric(difftime(Sys.time(), j$t0, units = "secs"))
      if (future::resolved(j$future)) {
        v <- tryCatch(future::value(j$future), error = function(e) list(res = list(ok = FALSE, error = paste("R error:", conditionMessage(e))), rng_kind = NA, secs = el))
        v$timed_out <- FALSE; results[[nm]] <- v; done[nm] <- TRUE
        cat(sprintf("  [%s] finished in %.0f s (RNG kind inside run: %s; ok = %s)\n", nm, v$secs, v$rng_kind, isTRUE(v$res$ok)))
      } else if (el > cap) {
        pid <- tryCatch(as.integer(readLines(j$pidfile)), error = function(e) NA)
        if (!is.na(pid)) tools::pskill(pid, tools::SIGKILL)
        results[[nm]] <- list(res = list(ok = FALSE, error = sprintf("did not finish within the %d s wall-clock cap", cap)), rng_kind = NA, secs = el, timed_out = TRUE)
        done[nm] <- TRUE; killed <- TRUE
        cat(sprintf("  [%s] NOT FINISHED after %.0f s - worker killed (cap %d s)\n", nm, el, cap))
      }
    }
    if (!all(done)) Sys.sleep(5)
  }
  attr(results, "killed") <- killed
  results
}
cat("  Config A (shipped defaults: ncomp tuned by perf(), keepX manual 20,10):\n")
jobsA <- list(A_async = launch(final_layers, outcome_full, val$shared_ids, params_default, SEED, "async"),
              A_sync  = launch(final_layers, outcome_full, val$shared_ids, params_default, SEED, "sync"))
resA <- collect(jobsA, CAP_SEC)
if (isTRUE(attr(resA, "killed"))) { try(parallel::stopCluster(cl), silent = TRUE); cl <- new_cluster(2) }
cat("  Config B (manual ncomp = 2, keepX manual 20,10):\n")
jobsB <- list(B_async = launch(final_layers, outcome_full, val$shared_ids, params_manual2, SEED, "async"),
              B_sync  = launch(final_layers, outcome_full, val$shared_ids, params_manual2, SEED, "sync"))
resB <- collect(jobsB, CAP_SEC)
if (isTRUE(attr(resB, "killed"))) { try(parallel::stopCluster(cl), silent = TRUE); cl <- new_cluster(2) }
runs <- c(resA, resB)
run_info <- list(A_async = list(config = "A: shipped defaults (ncomp tuned)", rng_path = "before 4 Dec 2026: future seed=TRUE, L'Ecuyer-CMRG"),
                 A_sync  = list(config = "A: shipped defaults (ncomp tuned)", rng_path = "current application path: Mersenne-Twister"),
                 B_async = list(config = "B: manual ncomp = 2", rng_path = "before 4 Dec 2026: future seed=TRUE, L'Ecuyer-CMRG"),
                 B_sync  = list(config = "B: manual ncomp = 2", rng_path = "current application path: Mersenne-Twister"))
PRIMARY <- if (isTRUE(runs$A_sync$res$ok)) "A_sync" else "B_sync"
kv("PRIMARY run", sprintf("%s - %s; %s", PRIMARY, run_info[[PRIMARY]]$config, run_info[[PRIMARY]]$rng_path))
if (!identical(PRIMARY, "A_sync")) cat(sprintf("  !! The shipped-default run did not complete (%s); falling back to manual ncomp = 2, keepX = 20,10.\n", runs$A_sync$res$error))

## ---------------------------------------------------------------------------------------------------------
## 7. Summaries per run (the app's own summary functions)
## ---------------------------------------------------------------------------------------------------------
fmt_ci <- function(a, lo, hi) sprintf("%.3f [%.3f-%.3f]", a, lo, hi)
summarise_run <- function(key) {
  r <- runs[[key]]; info <- run_info[[key]]
  hdr("7. Result - %s | %s | %s", key, info$config, info$rng_path)
  if (!isTRUE(r$res$ok)) { cat("  FAILED:", r$res$error, "\n"); return(list(key = key, ok = FALSE, error = r$res$error)) }
  res <- r$res; p <- res$diablo$params
  ps <- mi_diablo_performance_summary(res$diablo); oof <- res$diablo$oof; ho <- res$holdout
  tr <- res$train_ids; te <- res$test_ids
  comp_tab <- function(ids) { m <- meta[ids, , drop = FALSE]; paste(sprintf("%s/%s = %d", rep(sort(unique(meta$group)), each = 2), rep(c("F", "M"), 2), as.integer(t(table(factor(m$group, sort(unique(meta$group))), factor(m$sex, c("F", "M")))))), collapse = "; ") }
  kv("wall-clock seconds", round(r$secs)); kv("RNG kind inside run", r$rng_kind); kv("seed", SEED)
  kv("hold-out fraction", res$holdout_frac)
  kv("training n (by class)", sprintf("%d (%s)", length(tr), paste(sprintf("%s = %d", names(table(outcome_full[tr])), as.integer(table(outcome_full[tr]))), collapse = ", ")))
  kv("training group/sex", comp_tab(tr))
  kv("hold-out n (by class)", sprintf("%d (%s)", length(te), paste(sprintf("%s = %d", names(table(outcome_full[te])), as.integer(table(outcome_full[te]))), collapse = ", ")))
  kv("hold-out group/sex", comp_tab(te)); kv("hold-out sample IDs", te)
  kv("ncomp", sprintf("%d (mode: %s)", p$ncomp, p$ncomp_mode)); kv("ncomp note", p$ncomp_note %||% "set manually")
  kv("keepX Transcriptomics", p$keepX$Transcriptomics); kv("keepX Methylomics", p$keepX$Methylomics); kv("keepX mode", p$keepx_mode)
  kv("design (off-diagonal)", p$design["Transcriptomics", "Methylomics"]); kv("design mode", p$design_mode)
  kv("validation", sprintf("%s, %d folds x %d repeats", p$validation_method, p$folds, p$nrepeat)); kv("prediction distance (resolved)", sprintf("%s (mode: %s)", p$distance, p$distance_mode)); kv("scale", p$scale)
  kv("error-rate source", ps$error_source); kv("CV BER / overall error", sprintf("%.3f / %.3f", ps$ber, ps$overall_error))
  oof_call <- multi_auroc_call(oof$auc, oof$ci_lo, oof$ci_hi)
  kv("OOF AUROC [95% CI, DeLong]", fmt_ci(oof$auc, oof$ci_lo, oof$ci_hi)); kv("OOF n / folds x repeats / nested", sprintf("%d / %d x %d / %s", oof$n_used, oof$folds, oof$nrepeat, oof$nested))
  kv("OOF positive class", oof$pos_class); kv("OOF BER (weighted vote)", round(oof$ber, 3)); kv("multi_auroc_call(OOF)", oof_call)
  kv("single 5-fold CV ROC AUC (plotted 'Cross-validated ROC', no CI)", if (!is.null(res$cv_roc)) sprintf("%.3f (n = %d, %d folds)", res$cv_roc$auc, res$cv_roc$n_used, res$cv_roc$folds) else "NULL")
  if (is.null(ho) || !isTRUE(ho$ok)) { kv("HOLD-OUT", sprintf("not scored: %s", ho$error %||% "NULL")) } else {
    kv("HOLD-OUT AUROC [95% CI, DeLong]", fmt_ci(ho$auc, ho$ci_lo, ho$ci_hi)); kv("hold-out n scored (by class)", sprintf("%d (%s)", ho$n, paste(sprintf("%s = %d", names(ho$n_per_class), as.integer(ho$n_per_class)), collapse = ", ")))
    kv("hold-out BER", round(ho$ber, 3)); kv("app verdict multi_auroc_call(hold-out)", ho$auroc_call); kv("excludes_chance (direction-blind flag)", ho$excludes_chance)
    cat("  hold-out confusion (truth x predicted):\n"); print(ho$confusion); cat("  hold-out scores:\n"); print(ho$scores, row.names = FALSE)
  }
  sig <- mb_signature_table(res$diablo)
  n_by <- as.data.frame(table(omics = sig$omics, component = sig$component), stringsAsFactors = FALSE)
  cat("  selected features per block x component:\n"); print(n_by, row.names = FALSE)
  top10 <- do.call(rbind, lapply(split(sig[sig$component == 1, ], sig$omics[sig$component == 1]), function(x) utils::head(x[order(-abs(x$loading)), ], 10)))
  cat("  top 10 by |loading| per block, component 1:\n"); print(top10[, c("omics", "rank_within_block", "feature", "loading", "selection_frequency", "stability_category")], row.names = FALSE)
  cc <- mb_component_correlation(res$diablo$fit); kv("component-1 block-score correlation (training)", round(cc$r, 3))
  repro <- mb_reproducibility_table(res$diablo, "Active Multi-Omics Dataset (Dataset 1 + Dataset 2)",
                                    sprintf("Variance prefilter before cross-validation (Transcriptomics <= %s features, Methylomics <= %s features); each block mean-centered and scaled to unit variance inside DIABLO.", format(max_t, big.mark = ","), format(max_m, big.mark = ",")), SEED)
  perf_row <- data.frame(run = key, config = info$config, rng_path = info$rng_path, rng_kind = r$rng_kind, seed = SEED, wall_secs = round(r$secs),
    n_train = length(tr), n_train_NC = sum(outcome_full[tr] == "NC"), n_train_SSc = sum(outcome_full[tr] == "SSc"),
    n_holdout = length(te), n_holdout_NC = sum(outcome_full[te] == "NC"), n_holdout_SSc = sum(outcome_full[te] == "SSc"),
    holdout_ids = paste(te, collapse = ";"), ncomp = p$ncomp, ncomp_mode = p$ncomp_mode,
    keepX_T = paste(p$keepX$Transcriptomics, collapse = ","), keepX_M = paste(p$keepX$Methylomics, collapse = ","), design = p$design[1, 2],
    cv_folds = p$folds, cv_repeats = p$nrepeat, distance = p$distance, cv_BER = ps$ber, cv_overall_error = ps$overall_error,
    oof_auc = oof$auc, oof_ci_lo = oof$ci_lo, oof_ci_hi = oof$ci_hi, oof_n = oof$n_used, oof_call = oof_call, cv_roc_single_5fold_auc = res$cv_roc$auc %||% NA,
    holdout_auc = ho$auc %||% NA, holdout_ci_lo = ho$ci_lo %||% NA, holdout_ci_hi = ho$ci_hi %||% NA, holdout_n = ho$n %||% NA, holdout_BER = ho$ber %||% NA,
    holdout_app_call = ho$auroc_call %||% NA, component1_block_correlation = cc$r, stringsAsFactors = FALSE)
  list(key = key, ok = TRUE, res = res, sig = sig, top10 = top10, perf_row = perf_row, repro = repro)
}
summ <- lapply(stats::setNames(names(runs), names(runs)), summarise_run)

## ---------------------------------------------------------------------------------------------------------
## 8. SNF Clustering tab with defaults (+ default 20-subsample stability) and the Integration tab's post-hoc
##    outcome evaluation (ARI / NMI / Fisher). Same two RNG paths as above.
## ---------------------------------------------------------------------------------------------------------
hdr("8. SNF (unsupervised) with defaults")
sd_ <- sfc_active_dataset(multi_dataset)
sv_raw <- sfc_validate_dataset(sd_$layers, sd_$sample_meta)
snf_ready <- list()
for (b in sv_raw$block_labels) {
  pp <- sfc_preprocess_block(sd_$layers[[b]], transform = "none", missing_method = "none", missing_threshold = 50, filter_criterion = "none", filter_top_n = min(2000, ncol(sd_$layers[[b]])))
  if (!isTRUE(pp$ok)) stop(sprintf("SNF preprocessing failed for %s: %s", b, pp$error))
  snf_ready[[b]] <- pp$mat
}
sv2 <- sfc_validate_dataset(snf_ready, sd_$sample_meta); selig <- sfc_eligibility(sv2)
kv("SNF eligibility", if (isTRUE(selig$ok)) sprintf("ok (%s)", selig$mode) else selig$reason)
if (!isTRUE(selig$ok)) stop("SNF not eligible.")
k_range <- mi_snf_feasible_k_range(max(sv2$n_shared, 4))
input_snf <- list(standardize = TRUE, k_auto = FALSE, alpha_auto = FALSE, t_auto = FALSE, k = k_range$default, alpha = MI_SNF_ALPHA_RANGE$default,
                  t = MI_SNF_T_CANDIDATES[2], cluster_auto = FALSE, n_clusters = 2, cluster_method = "spectral", seed = 1)
snf_params <- eval(sc_params_expr, list(input = input_snf), globalenv())
cat("  sc_params() with UI defaults:\n"); str(snf_params)
kv("K feasible range (min/default/max)", unlist(k_range)); kv("features per block used by SNF", sprintf("%s = %d", names(snf_ready), vapply(snf_ready, ncol, integer(1))))
snf_layers <- lapply(snf_ready[names(snf_ready)], function(m) m[sv2$shared_ids, , drop = FALSE])
launch_snf <- function(layers, params, rng_path) future::future({
  rng_kind <- RNGkind()[1]; t0 <- Sys.time()
  o <- sfc_snf_run_with_stability(layers, params)
  list(out = o, rng_kind = rng_kind, secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}, seed = if (identical(rng_path, "async")) TRUE else NULL)
snf_f <- list(async = launch_snf(snf_layers, snf_params, "async"), sync = launch_snf(snf_layers, snf_params, "sync"))
snf_runs <- lapply(snf_f, function(f) tryCatch(future::value(f), error = function(e) list(out = list(ok = FALSE, error = conditionMessage(e)), rng_kind = NA, secs = NA)))
snf_rows <- list(); snf_clusters <- data.frame(sample = sv2$shared_ids, group = meta[sv2$shared_ids, "group"], sex = meta[sv2$shared_ids, "sex"], stringsAsFactors = FALSE)
snf_stab_rows <- list()
for (nm in names(snf_runs)) {
  sr <- snf_runs[[nm]]
  cat(sprintf("\n  --- SNF, %s path (RNG kind %s, %.0f s) ---\n", nm, sr$rng_kind, sr$secs %||% NA))
  if (!isTRUE(sr$out$ok)) { cat("  FAILED:", sr$out$error, "\n"); next }
  res_s <- sr$out$res; st <- sr$out$stability; p <- res_s$params
  ph <- mi_snf_posthoc_outcome(res_s, outcome_full, sv2$shared_ids)
  ct <- sfc_test_categorical(res_s$clusters, outcome_full)
  ct_sex <- sfc_test_categorical(res_s$clusters, stats::setNames(meta$sex, rownames(meta)))
  cat(paste0("    ", sfc_summary_lines(res_s, st), collapse = "\n"), "\n")
  kv("eigen-gap / rotation-cost estimates of #clusters", sprintf("%s = %s", names(res_s$cluster_estimate), unlist(res_s$cluster_estimate)))
  cat("  cluster x group:\n"); print(ph$table)
  kv("ARI (cluster vs group)", round(ph$ari, 4)); kv("NMI (cluster vs group)", round(ph$nmi, 4)); kv("Fisher exact p (cluster vs group)", signif(ph$fisher_p, 4))
  kv("Cramer's V (sfc_test_categorical)", round(ct$effect, 4)); kv("Fisher exact p cluster vs sex / Cramer's V", sprintf("%s / %s", signif(ct_sex$p_value, 4), round(ct_sex$effect, 4)))
  if (isTRUE(st$ok)) { kv("stability verdict", st$verdict); kv("stability mean ARI (SD)", sprintf("%.3f (%.3f)", st$mean_ari, st$sd_ari)); kv("resamples ok / requested / distinct / failed", c(st$n_resamples, st$n_requested, st$n_distinct_subsamples, st$n_failed)); kv("subsample size", sprintf("%d of %d (frac %.2f), seed %d", st$n_sub, p$n_samples, st$subsample_frac, st$seed))
    snf_stab_rows[[nm]] <- data.frame(rng_path = nm, resample = seq_along(st$ari), ari_vs_full_clustering = st$ari)
  } else kv("stability", sprintf("not computed: %s", st$error %||% "unknown"))
  snf_clusters[[paste0("snf_cluster_", nm)]] <- as.integer(res_s$clusters[snf_clusters$sample])
  snf_rows[[nm]] <- data.frame(rng_path = nm, rng_kind = sr$rng_kind, n = p$n_samples, blocks = paste(p$blocks, collapse = " + "), features = paste(vapply(snf_layers, ncol, integer(1)), collapse = " + "),
    K = p$k, K_mode = p$k_mode, alpha = p$alpha, alpha_mode = p$alpha_mode, T = p$t, T_mode = p$t_mode, n_clusters = p$n_clusters, cluster_mode = p$cluster_mode,
    cluster_method = p$cluster_method, standardize = p$standardize, seed = p$seed, cluster_sizes = paste(as.integer(table(res_s$clusters)), collapse = "/"),
    eigengap_best = res_s$cluster_estimate[["Eigen-gap best"]] %||% NA, ARI_vs_group = ph$ari, NMI_vs_group = ph$nmi, fisher_p_vs_group = ph$fisher_p, cramers_v_vs_group = ct$effect,
    fisher_p_vs_sex = ct_sex$p_value, stability_verdict = if (isTRUE(st$ok)) st$verdict else NA, stability_mean_ari = if (isTRUE(st$ok)) st$mean_ari else NA,
    stability_sd_ari = if (isTRUE(st$ok)) st$sd_ari else NA, stability_resamples_ok = if (isTRUE(st$ok)) st$n_resamples else NA, stability_subsample_frac = if (isTRUE(st$ok)) st$subsample_frac else NA,
    stability_seed = if (isTRUE(st$ok)) st$seed else NA, stringsAsFactors = FALSE)
}
try(parallel::stopCluster(cl), silent = TRUE); future::plan(future::sequential)

## ---------------------------------------------------------------------------------------------------------
## 9. Tables
## ---------------------------------------------------------------------------------------------------------
hdr("9. Writing tables")
wcsv <- function(x, f) { utils::write.csv(x, out(f), row.names = FALSE); cat("  wrote", out(f), "\n") }
ok_keys <- names(summ)[vapply(summ, function(s) isTRUE(s$ok), logical(1))]
perf_tbl <- do.call(rbind, lapply(summ[ok_keys], `[[`, "perf_row")); perf_tbl$primary <- perf_tbl$run == PRIMARY
wcsv(counts_tbl, "cs4_sample_counts_group_sex.csv")
feat_tbl <- data.frame(layer = c("Transcriptomics (Dataset 1)", "Methylomics (Dataset 2)"), features_uploaded = vapply(mats, ncol, integer(1)),
                       features_after_workspace_preprocessing = vapply(scaled, ncol, integer(1)), features_after_biomarker_variance_prefilter = vapply(final_layers, ncol, integer(1)),
                       features_used_by_SNF = vapply(snf_layers, ncol, integer(1)), stringsAsFactors = FALSE)
wcsv(feat_tbl, "cs4_feature_counts.csv"); wcsv(prep_tbl, "cs4_workspace_preprocessing.csv"); wcsv(prefilter_diag, "cs4_variance_prefilter_diagnostic.csv")
wcsv(perf_tbl, "cs4_diablo_performance_all_runs.csv")
for (k in ok_keys) {
  s <- summ[[k]]
  wcsv(s$sig, sprintf("cs4_diablo_signature_%s.csv", k)); wcsv(s$top10, sprintf("cs4_diablo_top10_comp1_%s.csv", k)); wcsv(s$repro, sprintf("cs4_diablo_parameters_%s.csv", k))
  if (isTRUE(s$res$holdout$ok)) wcsv(s$res$holdout$scores, sprintf("cs4_holdout_scores_%s.csv", k))
  wcsv(data.frame(sample_id = names(s$res$diablo$oof$scores), outcome = as.character(outcome_full[names(s$res$diablo$oof$scores)]), oof_score_mean_over_repeats = as.numeric(s$res$diablo$oof$scores)), sprintf("cs4_oof_scores_%s.csv", k))
}
samp_tbl <- data.frame(sample = ov$shared_ids, group = meta[ov$shared_ids, "group"], sex = meta[ov$shared_ids, "sex"], age = meta[ov$shared_ids, "age"], stringsAsFactors = FALSE)
for (k in ok_keys) samp_tbl[[paste0("set_", k)]] <- ifelse(samp_tbl$sample %in% summ[[k]]$res$test_ids, "holdout", "train")
samp_tbl <- merge(samp_tbl, snf_clusters[, setdiff(colnames(snf_clusters), c("group", "sex")), drop = FALSE], by = "sample", all.x = TRUE, sort = FALSE)
wcsv(samp_tbl, "cs4_sample_table.csv")
if (length(snf_rows) > 0) wcsv(do.call(rbind, snf_rows), "cs4_snf_results.csv")
if (length(snf_stab_rows) > 0) wcsv(do.call(rbind, snf_stab_rows), "cs4_snf_stability_resamples.csv")
pk <- c("mixOmics", "SNFtool", "pROC", "caret", "future", "promises", "parallelly", "data.table", "limma", "cluster", "ggplot2", "BiocParallel")
ver_tbl <- rbind(data.frame(item = c("R", "platform", "git HEAD", "git branch", "default RNG kind (main session)"), value = c(R.version.string, R.version$platform, git_head, git_branch, RNGkind()[1])),
                 data.frame(item = pk, value = vapply(pk, function(p) as.character(utils::packageVersion(p)), character(1))))
wcsv(ver_tbl, "cs4_versions.csv")

## Comparison with the remembered 2026-09-08 result (n = 37, 18 SSc / 19 NC; manual ncomp = 2, keepX 20,10;
## OOF 5x5 AUROC 0.90 [0.77-1.00]; hold-out n = 6 AUROC 0.67 [0.01-1.00]; verdict "chance").
mem <- list(n = 37, n_SSc = 18, n_NC = 19, ncomp = 2, keepX = "20,10", oof = c(0.90, 0.77, 1.00), n_holdout = 6, ho = c(0.67, 0.01, 1.00), call = "chance")
r2 <- function(x) sprintf("%.2f", x)
cmp_rows <- list(data.frame(item = "n matched (SSc / NC)", remembered = "37 (18 / 19)", run = "all", new = sprintf("%d (%d / %d)", ov$n_shared, sum(meta[ov$shared_ids, "group"] == "SSc"), sum(meta[ov$shared_ids, "group"] == "NC")),
                            verdict = if (ov$n_shared == 37 && sum(meta[ov$shared_ids, "group"] == "SSc") == 18) "reproduced exactly" else "different"))
for (k in ok_keys) {
  pr <- summ[[k]]$perf_row
  add <- function(item, remembered, new, same) cmp_rows[[length(cmp_rows) + 1]] <<- data.frame(item = item, remembered = remembered, run = k, new = new, verdict = if (same) "reproduced exactly (to 2 d.p.)" else "different")
  add("ncomp", "2 (manual)", sprintf("%d (%s)", pr$ncomp, pr$ncomp_mode), pr$ncomp == 2)
  add("keepX per block", "20,10", sprintf("T %s | M %s", pr$keepX_T, pr$keepX_M), identical(pr$keepX_T, "20,10") && identical(pr$keepX_M, "20,10"))
  add("OOF AUROC [95% CI]", "0.90 [0.77-1.00]", sprintf("%s [%s-%s]", r2(pr$oof_auc), r2(pr$oof_ci_lo), r2(pr$oof_ci_hi)), all(r2(c(pr$oof_auc, pr$oof_ci_lo, pr$oof_ci_hi)) == r2(mem$oof)))
  add("hold-out n", "6", as.character(pr$n_holdout), pr$n_holdout == 6)
  add("hold-out AUROC [95% CI]", "0.67 [0.01-1.00]", sprintf("%s [%s-%s]", r2(pr$holdout_auc), r2(pr$holdout_ci_lo), r2(pr$holdout_ci_hi)), all(r2(c(pr$holdout_auc, pr$holdout_ci_lo, pr$holdout_ci_hi)) == r2(mem$ho)))
  add("app verdict on hold-out", "chance", as.character(pr$holdout_app_call), identical(pr$holdout_app_call, "chance"))
}
cmp_tbl <- do.call(rbind, cmp_rows); wcsv(cmp_tbl, "cs4_comparison_with_remembered_20260908.csv")
hdr("Comparison with remembered numbers"); print(cmp_tbl, row.names = FALSE, right = FALSE)
saveRDS(list(runs = runs, snf = snf_runs, perf = perf_tbl, primary = PRIMARY), out("cs4_results.rds")); cat("  wrote", out("cs4_results.rds"), "\n")

## ---------------------------------------------------------------------------------------------------------
## 10. Figures (300 dpi, white background). Blue = out-of-fold CV on the training samples, orange = sealed hold-out.
## ---------------------------------------------------------------------------------------------------------
hdr("10. Figures")
COL <- c(oof = "#2a78d6", holdout = "#eb6834"); INK <- "#0b0b0b"; INK2 <- "#52514e"
theme_cs <- theme_minimal(base_size = 11) + theme(plot.background = element_rect(fill = "white", colour = NA), panel.background = element_rect(fill = "white", colour = NA),
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e6e5e1", linewidth = 0.3), axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK),
  plot.title = element_text(colour = INK, face = "bold", size = 12), plot.subtitle = element_text(colour = INK2, size = 9.5), plot.caption = element_text(colour = INK2, size = 7.5, hjust = 0),
  legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(colour = INK, size = 9.5), plot.title.position = "plot", plot.caption.position = "plot")
roc_df <- function(roc_obj, label) { o <- order(1 - roc_obj$specificities, roc_obj$sensitivities); data.frame(fpr = (1 - roc_obj$specificities)[o], tpr = roc_obj$sensitivities[o], series = label) }
make_figs <- function(k, suffix = "") {
  s <- summ[[k]]; if (!isTRUE(s$ok) || !isTRUE(s$res$holdout$ok)) { cat("  no figures for", k, "\n"); return(invisible()) }
  pr <- s$perf_row; oof <- s$res$diablo$oof; ho <- s$res$holdout
  lab_oof <- sprintf("Out-of-fold CV, training set (n = %d): AUROC %.2f [%.2f-%.2f]", pr$oof_n, pr$oof_auc, pr$oof_ci_lo, pr$oof_ci_hi)
  lab_ho <- sprintf("Sealed hold-out (n = %d): AUROC %.2f [%.2f-%.2f]", pr$holdout_n, pr$holdout_auc, pr$holdout_ci_lo, pr$holdout_ci_hi)
  dd <- rbind(roc_df(oof$roc, lab_oof), roc_df(ho$roc, lab_ho)); dd$series <- factor(dd$series, levels = c(lab_oof, lab_ho))
  cap <- sprintf("ArthOMix Multi-Omics > Biomarker Discovery, GSE117931 (SSc vs NC). DIABLO ncomp = %d (%s), keepX = %s per block, design = %.1f.\nOOF: %d-fold x %d repeats, per-fold refits, scores averaged over repeats. 95%% CI: DeLong. Positive class: %s. Seed %d (%s).",
                 pr$ncomp, pr$ncomp_mode, pr$keepX_T, pr$design, pr$cv_folds, pr$cv_repeats, ho$pos_class, pr$seed, pr$rng_kind)
  p1 <- ggplot(dd, aes(fpr, tpr, colour = series)) + geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#898781", linewidth = 0.4) +
    geom_path(linewidth = 0.9, lineend = "round") + geom_point(data = dd[dd$series == lab_ho, ], size = 2.2) +
    scale_colour_manual(values = stats::setNames(unname(COL), c(lab_oof, lab_ho))) + coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    scale_x_continuous(breaks = seq(0, 1, 0.25)) + scale_y_continuous(breaks = seq(0, 1, 0.25)) + guides(colour = guide_legend(ncol = 1)) +
    labs(title = "ROC: sealed hold-out vs out-of-fold cross-validation", subtitle = sprintf("Hold-out verdict from the app: \"%s\" (dashed line = chance)", pr$holdout_app_call), x = "1 - specificity", y = "Sensitivity", caption = cap) + theme_cs +
    theme(plot.margin = margin(10, 16, 8, 10))
  f1 <- out(sprintf("cs4_fig_roc_holdout_vs_oof%s.png", suffix)); ggsave(f1, p1, width = 6, height = 6.6, dpi = 300, bg = "white"); cat("  wrote", f1, "\n")
  bd <- data.frame(set = factor(c(sprintf("Out-of-fold CV\n(training, n = %d)", pr$oof_n), sprintf("Sealed hold-out\n(n = %d)", pr$holdout_n)), levels = c(sprintf("Out-of-fold CV\n(training, n = %d)", pr$oof_n), sprintf("Sealed hold-out\n(n = %d)", pr$holdout_n))),
                   auc = c(pr$oof_auc, pr$holdout_auc), lo = c(pr$oof_ci_lo, pr$holdout_ci_lo), hi = c(pr$oof_ci_hi, pr$holdout_ci_hi), key = c("oof", "holdout"),
                   call = c(pr$oof_call, pr$holdout_app_call))
  bd$lab <- sprintf("%.2f [%.2f-%.2f]\ncall: %s", bd$auc, bd$lo, bd$hi, gsub("_", " ", bd$call))
  p2 <- ggplot(bd, aes(set, auc, colour = key)) + geom_hline(yintercept = 0.5, linetype = "dashed", colour = "#898781", linewidth = 0.4) +
    annotate("text", x = 2.5, y = 0.5, label = "chance (0.5)", colour = INK2, size = 3, hjust = 1, vjust = -0.6) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.08, linewidth = 0.8) + geom_point(size = 3.6) +
    geom_text(aes(label = lab), colour = INK, size = 3.3, hjust = 0, nudge_x = 0.12, lineheight = 0.95) +
    scale_colour_manual(values = COL, guide = "none") + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0.02, 0.02))) +
    scale_x_discrete(expand = expansion(add = c(0.5, 0.95))) +
    labs(title = "AUROC: out-of-fold CV vs sealed hold-out", subtitle = "Point = AUROC, bar = DeLong 95% CI; call = app's multi_auroc_call()", x = NULL, y = "AUROC", caption = cap) + theme_cs +
    theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(colour = INK, size = 10))
  f2 <- out(sprintf("cs4_fig_auroc_oof_vs_holdout%s.png", suffix)); ggsave(f2, p2, width = 6.4, height = 5, dpi = 300, bg = "white"); cat("  wrote", f2, "\n")
}
make_figs(PRIMARY, "")
for (k in setdiff(ok_keys, PRIMARY)) make_figs(k, paste0("_", k))

hdr("Session")
kv("total wall-clock minutes", round(as.numeric(difftime(Sys.time(), T_START, units = "mins")), 1))
print(sessionInfo())
