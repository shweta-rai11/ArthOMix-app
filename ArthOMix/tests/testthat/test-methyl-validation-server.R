## Module 2 (Methylomics) - External Validation's live reactive pipeline, via
## testServer(). The pure functions (vld_feature_alignment, vld_sample_overlap,
## vld_compat_table, vld_bootstrap_ci, ...) already have thorough unit coverage
## in test-methyl-validation-functions.R - this file does NOT re-test that logic.
## It instead drives the real moduleServer through vld_do_run_external()'s
## reactive chain: cohort upload -> "Run External Validation" click -> guard
## rejections / frozen-model no-refit scoring, via the real UI-facing observers.

suppressWarnings(suppressMessages(
  source_from_app_root("global.R")
))
source_from_app_root(file.path("R", "methylomics", "functions", "parse_upload.R"))
source_from_app_root(file.path("R", "methylomics", "functions", "qc.R"))
source_from_app_root(file.path("R", "methylomics", "functions", "annotation.R"))
source_from_app_root(file.path("R", "methylomics", "13_Diagnostic_Classifier", "mod_methyl_diagnostic.R"))
source_from_app_root(file.path("R", "methylomics", "14_Validation", "mod_methyl_validation.R"))

## ---- Fixtures ----------------------------------------------------------

## A synthetic, already-fitted "frozen" model entry, built the same way
## dxm_do_run_model()/the model-run observer in mod_methyl_diagnostic.R would
## populate results$diagnostic_models - this module's only real input.
vld_synthetic_training_xy <- function(n_per_group = 20, seed = 501, cpg_prefix = "cg40000000") {
  set.seed(seed)
  n <- n_per_group * 2
  X <- as.data.frame(matrix(stats::rnorm(3 * n), n, 3))
  colnames(X) <- paste0(cpg_prefix, 1:3)
  rownames(X) <- paste0("TR", seq_len(n))
  y <- factor(rep(c(DXM_NEG, DXM_POS), each = n_per_group), levels = c(DXM_NEG, DXM_POS))
  X[, 1] <- X[, 1] + ifelse(y == DXM_POS, 1.2, 0)  # plant real signal so AUC isn't degenerate
  list(X = X, y = y)
}

vld_build_trained_model <- function(mid, X, y, feature_ids, ref_lab, comp_lab,
                                     sex_stratum = "female", seed = 42,
                                     ran_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S")) {
  spec <- DXM_MODEL_SPECS[[mid]]
  ctrl <- caret::trainControl(method = "cv", number = 3, classProbs = TRUE,
                               summaryFunction = caret::twoClassSummary, savePredictions = "final")
  set.seed(seed)
  fit_model <- caret::train(x = X, y = y, method = "glm", trControl = ctrl, metric = "ROC")
  fit <- list(model = fit_model, kind = "caret")
  prob_train <- dxm_predict_prob(fit$model, X)
  roc <- dxm_roc_bundle(y, prob_train)
  thr <- dxm_pick_threshold("youden", roc)
  metrics <- dxm_metrics_bundle(y, prob_train, thr, roc)
  list(model_id = mid, label = spec$label, kind = "caret",
       fit = fit, feature_ids = feature_ids, threshold = thr, analysis_type = "combined",
       ref_level = ref_lab, comp_level = comp_lab, sex_stratum = sex_stratum, mode = "upload", seed = seed,
       train_sample_ids = rownames(X), train_X = X, train_n = nrow(X), train_class_table = table(y),
       train_metrics = metrics, train_roc = roc, confusion_train = dxm_confusion(y, prob_train, thr),
       cv_roc = dxm_cv_roc_from_fit(fit_model),
       test_internal_metrics = metrics, ran_at = ran_at)
}

## External-cohort matrix (feature CpGs x samples) + sample sheet, uploaded as M-values directly
## (val_upload_scale = "m") so no beta<->M transform is needed for the synthetic values to make sense.
vld_cohort_files <- function(feature_ids, ref_lab, comp_lab, n_per_group = 10, seed = 777,
                              na_feature = NULL, na_group = NULL) {
  set.seed(seed)
  n <- n_per_group * 2
  mat <- matrix(stats::rnorm(length(feature_ids) * n), length(feature_ids), n,
                dimnames = list(feature_ids, paste0("V", seq_len(n))))
  grp <- rep(c(ref_lab, comp_lab), each = n_per_group)
  mat[1, grp == comp_lab] <- mat[1, grp == comp_lab] + 1.2
  if (!is.null(na_feature) && !is.null(na_group)) mat[na_feature, grp == na_group] <- NA
  sheet <- data.frame(sample = colnames(mat), group = grp, stringsAsFactors = FALSE)
  mat_path <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(probe = rownames(mat), mat, check.names = FALSE), mat_path, row.names = FALSE, na = "NA")
  sheet_path <- tempfile(fileext = ".csv")
  utils::write.csv(sheet, sheet_path, row.names = FALSE)
  list(mat_path = mat_path, sheet_path = sheet_path, n = n)
}

vld_load_cohort_inputs <- function(fx) {
  list(cohort_source = "upload",
       val_upload_matrix = list(datapath = fx$mat_path, name = "extmat.csv"),
       val_upload_scale = "m",
       val_upload_sheet = list(datapath = fx$sheet_path, name = "extsheet.csv"),
       val_upload_pheno_col = "group",
       val_upload_sex_stratum = "all")
}

## Captures every showNotification() call while `code` runs, by temporarily shadowing the
## (shiny-package, but unqualified-called) function in the global environment - vld_do_run_external()
## signals its guard rejections via showNotification()+return(FALSE), not validate()/stop(), so there
## is no condition to tryCatch(); this is how the real UI-facing rejection path is observed instead.
capture_notifications <- function(code) {
  msgs <- list()
  had_binding <- exists("showNotification", envir = globalenv(), inherits = FALSE)
  orig <- get("showNotification", envir = globalenv())
  on.exit({
    if (had_binding) assign("showNotification", orig, envir = globalenv())
    else if (exists("showNotification", envir = globalenv(), inherits = FALSE)) rm("showNotification", envir = globalenv())
  }, add = TRUE)
  assign("showNotification", function(ui, ..., type = "default") {
    msgs[[length(msgs) + 1]] <<- list(message = ui, type = type)
    invisible(NULL)
  }, envir = globalenv())
  force(code)
  msgs
}

any_msg <- function(msgs, pattern) any(vapply(msgs, function(m) grepl(pattern, m$message, fixed = TRUE), logical(1)))

## ---- Tests --------------------------------------------------------------

test_that("external validation scores a synthetic cohort through the real reactive chain with the frozen model - no refit (identical fitted model object before/after), coefficients unchanged", {
  tr <- vld_synthetic_training_xy(seed = 9001)
  feature_ids <- colnames(tr$X)
  model_entry <- vld_build_trained_model("lr", tr$X, tr$y, feature_ids, ref_lab = "Control", comp_lab = "RA",
                                          ran_at = "2026-09-23 11:00:00")
  key <- "lr_key"
  results <- shiny::reactiveValues(diagnostic_models = stats::setNames(list(model_entry), key))
  dataset <- shiny::reactiveValues()
  fx <- vld_cohort_files(feature_ids, ref_lab = "Control", comp_lab = "RA", seed = 9002)

  shiny::testServer(mod_methyl_validation_server, args = list(id = "vld", dataset = dataset, results = results), {
    do.call(session$setInputs, vld_load_cohort_inputs(fx))
    session$setInputs(load_upload_btn = 1)
    expect_true(cohort$loaded)
    expect_equal(cohort$ref_lab, "Control")
    expect_equal(cohort$comp_lab, "RA")

    before_model <- results$diagnostic_models[[key]]$fit$model
    before_coefs <- stats::coef(before_model$finalModel)

    session$setInputs(lr_run_btn = 1)

    expect_true(isTRUE(model_states[["lr"]]$ran))
    expect_true(is.finite(model_states[["lr"]]$ext_metrics$auc))
    expect_true(model_states[["lr"]]$ext_metrics$auc >= 0 && model_states[["lr"]]$ext_metrics$auc <= 1)
    expect_equal(model_states[["lr"]]$n_used, fx$n)
    expect_equal(length(shiny::reactiveValuesToList(vruns)), 1L)

    ## No refit: the stored model object (and its fitted coefficients) is byte-identical before and after -
    ## vld_do_run_external() never writes back to results$diagnostic_models and never calls train()/glm() again.
    after_model <- results$diagnostic_models[[key]]$fit$model
    after_coefs <- stats::coef(after_model$finalModel)
    expect_identical(before_model, after_model)
    expect_identical(before_coefs, after_coefs)
  })
})

test_that("a model trained on different class labels than the loaded cohort is rejected end-to-end via the real run-button path (guard ~mod_methyl_validation.R:97-99)", {
  tr <- vld_synthetic_training_xy(seed = 9101)
  feature_ids <- colnames(tr$X)
  ## Two models; the LATEST (by ran_at) determines the cohort's expected labels via ref_model().
  model_svm <- vld_build_trained_model("svm", tr$X, tr$y, feature_ids, ref_lab = "HC", comp_lab = "Disease",
                                        ran_at = "2026-09-23 10:00:00")
  model_lr <- vld_build_trained_model("lr", tr$X, tr$y, feature_ids, ref_lab = "Control", comp_lab = "RA",
                                       ran_at = "2026-09-23 09:00:00")
  results <- shiny::reactiveValues(diagnostic_models = list(svm_key = model_svm, lr_key = model_lr))
  dataset <- shiny::reactiveValues()
  ## Cohort labeled to match the latest model (svm: HC/Disease) so it loads successfully.
  fx <- vld_cohort_files(feature_ids, ref_lab = "HC", comp_lab = "Disease", seed = 9102)

  msgs <- list()
  shiny::testServer(mod_methyl_validation_server, args = list(id = "vld", dataset = dataset, results = results), {
    do.call(session$setInputs, vld_load_cohort_inputs(fx))
    session$setInputs(load_upload_btn = 1)
    expect_true(cohort$loaded)
    expect_equal(cohort$ref_lab, "HC")
    expect_equal(cohort$comp_lab, "Disease")

    ## Now run the LR tab's model, whose labels (Control/RA) mismatch the loaded cohort (HC/Disease).
    msgs <<- capture_notifications({
      session$setInputs(lr_run_btn = 1)
    })
    expect_false(isTRUE(model_states[["lr"]]$ran))
    expect_null(model_states[["lr"]]$ext_metrics)
  })

  expect_true(any_msg(msgs, "different class labels"))
})

test_that("validation samples with missing values at required CpGs are excluded (never imputed); when that empties one class, the run is rejected end-to-end via the real run-button path (guards ~107-114)", {
  tr <- vld_synthetic_training_xy(seed = 9201)
  feature_ids <- colnames(tr$X)
  model_entry <- vld_build_trained_model("lr", tr$X, tr$y, feature_ids, ref_lab = "Control", comp_lab = "RA",
                                          ran_at = "2026-09-23 11:00:00")
  key <- "lr_key"
  results <- shiny::reactiveValues(diagnostic_models = stats::setNames(list(model_entry), key))
  dataset <- shiny::reactiveValues()
  ## Knock out feature 1 for every RA sample: complete.cases() drops the whole RA group,
  ## leaving only Control - the module must exclude, never impute, and then reject the single-class result.
  fx <- vld_cohort_files(feature_ids, ref_lab = "Control", comp_lab = "RA", seed = 9202,
                          na_feature = feature_ids[1], na_group = "RA")

  msgs <- list()
  shiny::testServer(mod_methyl_validation_server, args = list(id = "vld", dataset = dataset, results = results), {
    do.call(session$setInputs, vld_load_cohort_inputs(fx))
    session$setInputs(load_upload_btn = 1)
    expect_true(cohort$loaded)
    expect_true(any(is.na(cohort$m[feature_ids[1], ])))

    msgs <<- capture_notifications({
      session$setInputs(lr_run_btn = 1)
    })
    expect_false(isTRUE(model_states[["lr"]]$ran))
    expect_null(model_states[["lr"]]$ext_metrics)
  })

  expect_true(any_msg(msgs, "excluded"))
  expect_true(any_msg(msgs, "never imputed"))
  expect_true(any_msg(msgs, "only one class"))
})
