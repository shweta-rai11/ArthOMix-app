source("reproduce/case_studies/gui_20261008/helpers.R")
LOGF <- file.path(OUT, "cs1sens.log"); unlink(LOGF)
D <- file.path(APP_DIR, "data/examples/transcriptomics_upload/probelevel")
EXPR <- file.path(D, "GSE55457_probe_expression_matrix.csv"); META <- file.path(D, "GSE55457_sample_metadata.csv"); ANNOT <- file.path(D, "GPL96_probe_to_gene_annotation.csv")
app <- start_app("cs1sens"); on.exit(try(app$stop(), silent = TRUE), add = TRUE); idle(app, 120000); logf("app up")
app$set_inputs(sidebar_tabs = "transcriptomics"); idle(app); app$set_inputs(tx_menu = "Sub-modules"); idle(app); app$click("sm_toggle_dge"); idle(app, 60000); wait_el(app, "#tx_dge-data_source", 60)
app$set_inputs(`tx_dge-data_source` = "upload"); idle(app); wait_el(app, "#tx_dge-dge_expr_file", 120); Sys.sleep(2)
run_de <- function(tag) {
  before <- txt(app, "#tx_dge-summary_ui"); app$click("tx_dge-run_btn"); idle(app, 180000)
  d <- Sys.time() + 240; repeat { t <- txt(app, "#tx_dge-summary_ui"); e <- errors_txt(app); if ((nzchar(t) && !identical(t, before) && grepl("genes tested", t)) || nzchar(e) || Sys.time() > d) break; Sys.sleep(2) }
  Sys.sleep(3); t <- txt(app, "#tx_dge-summary_ui"); e <- errors_txt(app); save_txt(paste0("cs1sens_", tag), paste0(t, "\n--- shiny errors: ", e)); logf(tag, ": ", gsub("\\s+", " ", substr(t, 1, 420)), " | err: ", e)
}
## A. no annotation file, declared normalized
app$upload_file(`tx_dge-dge_expr_file` = EXPR); idle(app, 60000); app$upload_file(`tx_dge-dge_meta_file` = META); idle(app, 60000)
wait_input(app, "tx_dge-map_sample_id", 60); Sys.sleep(3); cc <- wait_input(app, "tx_dge-contrast_col", 60); if (!identical(cc, "group")) { app$set_inputs(`tx_dge-contrast_col` = "group"); idle(app) }; Sys.sleep(2)
dump_inputs(app, "tx_dge-", "cs1sens_inputs_noannot")
run_de("noannot_naive")
app$set_inputs(`tx_dge-covariate_col` = "sex"); idle(app); wait_input(app, "tx_dge-covariate_mode", 30); app$set_inputs(`tx_dge-covariate_mode` = "adjust"); idle(app); Sys.sleep(1)
run_de("noannot_sexadj")
## B. with annotation, declared already log-transformed
app$upload_file(`tx_dge-dge_annot_file` = ANNOT); idle(app, 60000); wait_input(app, "tx_dge-map_annot_symbol", 60); Sys.sleep(2)
app$set_inputs(`tx_dge-dge_declared_data_type` = "logtransformed"); idle(app); Sys.sleep(2); save_txt("cs1sens_logtransformed_warning", txt(app, "#tx_dge-upload_type_warning_ui"))
run_de("logtrans_sexadj")
app$set_inputs(`tx_dge-covariate_col` = "(none)"); idle(app); Sys.sleep(1)
run_de("logtrans_naive")
## C. declared raw counts (expected refusal)
app$set_inputs(`tx_dge-dge_declared_data_type` = "raw"); idle(app); Sys.sleep(2); save_txt("cs1sens_raw_warning", txt(app, "#tx_dge-upload_type_warning_ui"))
run_de("raw_naive"); shot(app, "cs1sens_raw_refusal")
logf("cs1sens done"); app$stop()
