suppressPackageStartupMessages(library(shinytest2))
out <- "/Users/swetarai/ArthOMix/ArthOMix/thesis_chapter/screenshots"
app_dir <- "/Users/swetarai/ArthOMix/ArthOMix"
setwd(tempdir())
app <- AppDriver$new(app_dir = app_dir, name = "shots", height = 1000, width = 1500, timeout = 120 * 1000, load_timeout = 600 * 1000,
                     shiny_args = list(port = httpuv::randomPort()))
on.exit(try(app$stop(), silent = TRUE), add = TRUE)
idle <- function(ms = 20000) try(app$wait_for_idle(timeout = ms), silent = TRUE)
shot <- function(name, sel = NULL) { Sys.sleep(1.5); app$get_screenshot(file.path(out, paste0(name, ".png")), selector = sel); cat("shot:", name, "\n") }
wait_html <- function(sel, pat, timeout = 60) { d <- Sys.time() + timeout; repeat { h <- tryCatch(app$get_html(sel), error = function(e) ""); if (grepl(pat, h, fixed = TRUE) || Sys.time() > d) return(h); Sys.sleep(1) } }
idle(60000)
shot("01_home")
app$set_inputs(sidebar_tabs = "modules"); idle(); shot("02_modules_catalogue")
app$set_inputs(sidebar_tabs = "transcriptomics"); idle()
app$set_inputs(tx_menu = "Dataset"); idle()
app$set_inputs(`tx_dataset-preloaded_choice` = "__default_merged__"); app$click("tx_dataset-load_preloaded_btn"); idle(60000)
wait_html("#tx_dataset-preloaded_load_message", "Loaded", 90)
shot("03_transcriptomics_dataset_preloaded")
app$set_inputs(tx_menu = "Sub-modules"); idle(); shot("04_transcriptomics_submodules")
app$click("sm_toggle_overview"); idle(30000); app$set_inputs(`tx_overview-tabs` = "Metadata"); idle(); shot("05_overview_metadata")
app$set_inputs(tx_menu = "Sub-modules"); idle(); app$click("sm_toggle_dge"); idle(30000)
d <- Sys.time() + 30; repeat { v <- app$get_values(input = "tx_dge-contrast_col")$input[["tx_dge-contrast_col"]]; if (!is.null(v) && nzchar(v) || Sys.time() > d) break; Sys.sleep(1) }
app$click("tx_dge-run_btn"); idle(120000); Sys.sleep(5)
shot("06_differential_expression_result")
app$set_inputs(tx_menu = "Sub-modules"); idle(); app$click("sm_toggle_diagnostic"); idle(30000); shot("07_diagnostic_model_setup")
app$set_inputs(tx_menu = "Sub-modules"); idle(); app$click("sm_toggle_biomarkercard"); idle(30000); shot("08_biomarker_card_select")
## methylomics
app$set_inputs(sidebar_tabs = "methylomics"); idle(); app$set_inputs(mx_menu = "Dataset"); idle(); shot("09_methylomics_dataset")
app$set_inputs(mx_menu = "Sub-modules"); idle(); shot("10_methylomics_submodules")
## cross-omics and multi-omics dataset tabs
app$set_inputs(sidebar_tabs = "crossomics"); idle(); app$set_inputs(cx_menu = "Dataset"); idle(); shot("11_crossomics_dataset")
app$set_inputs(sidebar_tabs = "multiomics"); idle(); app$set_inputs(mo_menu = "Dataset"); idle(); shot("12_multiomics_dataset_workspace")
## guided workflow
app$set_inputs(sidebar_tabs = "home"); idle()
app$click("home_start_analysis"); Sys.sleep(2); shot("13_start_analysis_dialog")
cat("done\n")
