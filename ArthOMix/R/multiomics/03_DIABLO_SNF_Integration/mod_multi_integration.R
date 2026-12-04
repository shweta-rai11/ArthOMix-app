## R/multiomics/03_DIABLO_SNF_Integration/mod_multi_integration.R
## Multi-omics Integration: live DIABLO (supervised) and SNF (unsupervised) fusion.

mod_multi_integration_config <- list(
  id = "integration", title = "Multi-omics Integration (DIABLO & SNF)", icon = "layer-group", group = "Data",
  description = "DIABLO (supervised) and SNF (unsupervised) integration, with single-omics comparison and sex-stratified analysis."
)

mi_stat_card <- function(value, label, color = ARTHOMIX_COLORS$blue) {
  div(class = "card", style = "flex:1 1 140px; text-align:center; padding:10px;",
      div(style = sprintf("font-size:1.3em; font-weight:600; color:%s;", color), value),
      div(style = "font-size:0.82em; color:var(--color-ink-muted, #898781);", label))
}

mi_warn <- function(...) div(class = "empty-note", style = "border-color: var(--color-warning, #eda100);", icon("triangle-exclamation"), " ", ...)
mi_ok   <- function(...) div(class = "empty-note", icon("circle-check"), " ", ...)
mi_stop <- function(...) div(class = "empty-note", style = "border-color: var(--color-danger, #e34948);", icon("circle-xmark"), " ", ...)

mod_multi_integration_ui <- function(id) {
  ns <- NS(id)
  tagList(
    uiOutput(ns("active_dataset_banner")),

    tabsetPanel(
      id = ns("tabs"), type = "tabs",
      tabPanel(
        "Data", br(),
        box(
          width = NULL, title = "1. Data selection", status = "primary", solidHeader = FALSE,
          radioButtons(ns("data_source"), "Data source",
                       choices = c("Active Multi-Omics Dataset (Dataset Workspace)" = "active", "Preloaded (RA anti-TNF cohort)" = "preloaded"),
                       selected = "active", inline = TRUE),
          conditionalPanel(condition = sprintf("input['%s'] == 'preloaded'", ns("data_source")),
                            selectInput(ns("preloaded_cell"), "Analysis cell", choices = MULTI_CELL_CHOICES, width = "100%")),
          uiOutput(ns("outcome_ui")),
          uiOutput(ns("source_note"))
        ),
        uiOutput(ns("validation_ui"))
      ),
      tabPanel("DIABLO", br(), fluidRow(column(4, uiOutput(ns("diablo_params_ui"))), column(8, uiOutput(ns("diablo_results_ui"))))),
      tabPanel("SNF", br(), fluidRow(column(4, uiOutput(ns("snf_params_ui"))), column(8, uiOutput(ns("snf_results_ui"))))),
      tabPanel("Compare", br(), uiOutput(ns("compare_ui"))),
      tabPanel("Sex-Stratified", br(), fluidRow(column(4, uiOutput(ns("ss_params_ui"))), column(8, uiOutput(ns("ss_results_ui")))))
    )
  )
}

mod_multi_integration_server <- function(id, multi_dataset = NULL, multi_results = NULL) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    output$active_dataset_banner <- renderUI(multi_active_dataset_banner(multi_dataset, multi_results))

    mi_dataset <- reactive({
      if (identical(input$data_source, "preloaded")) {
        req(input$preloaded_cell)
        mi_preloaded_cell_dataset(input$preloaded_cell)
      } else {
        if (is.null(multi_dataset) || !isTRUE(multi_dataset$active) || length(multi_dataset$layers %||% list()) < 1) {
          return(list(ok = FALSE, error = "No Active Multi-Omics Dataset yet. Build one on the Dataset Workspace tab, or switch to \"Preloaded RA anti-TNF cohort\" above."))
        }
        list(
          ok = TRUE, layers = multi_dataset$layers, sample_meta = multi_dataset$sample_meta, outcome_col = NULL,
          label = sprintf("Active Multi-Omics Dataset (%s)", paste(names(multi_dataset$layers), collapse = " + ")),
          provenance = sprintf("Active Multi-Omics Dataset from the Dataset Workspace tab (source: %s).", multi_dataset$source %||% "unknown"),
          preselected = mi_is_preselected(multi_dataset), preselection_note = multi_dataset$preselection_note, cell_key = multi_dataset$preselected_cell
        )
      }
    })
    ## B-019: NULL on outcome-blind data; otherwise the warning + stored nested result for the cell
    mi_presel <- reactive({
      d <- mi_dataset()
      if (!isTRUE(d$ok)) return(NULL)
      mi_preselection_info(d)
    })

    output$source_note <- renderUI({
      d <- mi_dataset()
      if (!isTRUE(d$ok)) return(mi_warn(d$error))
      tagList(mi_ok(d$provenance), mi_preselection_warning_ui(mi_presel()),
              if (!identical(input$data_source, "preloaded")) multi_harmonisation_note(multi_results, n_here = tryCatch(mi_val()$n_shared, error = function(e) NULL)))
    })

    outcome_candidates <- reactive({
      d <- mi_dataset()
      if (!isTRUE(d$ok) || is.null(d$sample_meta)) return(character(0))
      if (!is.null(d$outcome_col)) return(d$outcome_col)
      colnames(d$sample_meta)
    })

    output$outcome_ui <- renderUI({
      cands <- outcome_candidates()
      if (length(cands) == 0) return(mi_warn("No sample metadata with a candidate outcome column is available for this dataset."))
      selectInput(ns("outcome_col"), "Outcome variable", choices = cands, selected = multi_harmonisation_outcome_default(multi_results, cands), width = "100%")
    })

    mi_val <- reactive({
      d <- mi_dataset()
      if (!isTRUE(d$ok)) return(NULL)
      mi_validate_dataset(d$layers, d$sample_meta, outcome_col = NULL)
    })
    val_for_blocks <- function(blocks) {
      d <- mi_dataset()
      if (!isTRUE(d$ok)) return(NULL)
      blocks <- if (is.null(blocks)) names(d$layers) else intersect(blocks, names(d$layers))
      if (length(blocks) < 1) return(NULL)
      mi_validate_dataset(d$layers[blocks], d$sample_meta, outcome_col = NULL)
    }
    mi_outcome <- reactive({
      d <- mi_dataset(); v <- mi_val()
      if (!isTRUE(d$ok) || is.null(v) || is.null(input$outcome_col)) return(NULL)
      mi_outcome_summary(d$sample_meta, input$outcome_col, v$shared_ids)
    })

    output$validation_ui <- renderUI({
      d <- mi_dataset(); v <- mi_val(); o <- mi_outcome()
      if (!isTRUE(d$ok) || is.null(v)) return(NULL)
      if (!isTRUE(v$ok)) return(box(width = NULL, title = "2. Data validation", status = "primary", solidHeader = FALSE, mi_warn(v$error)))

      block_cards <- lapply(names(v$per_block), function(nm) {
        b <- v$per_block[[nm]]
        if (!isTRUE(b$ok)) return(mi_stat_card("-", nm, ARTHOMIX_COLORS$red))
        div(class = "card", style = "flex:1 1 200px; padding:12px;",
            div(style = "font-weight:600; margin-bottom:4px;", nm),
            div(style = "font-size:0.85em;", sprintf("Samples: %s | Features: %s", format(b$n_samples, big.mark = ","), format(b$n_features, big.mark = ","))),
            div(style = "font-size:0.85em;", sprintf("Missing: %.1f%% | Zero-variance: %d | Dup. samples: %d | Dup. features: %d", b$pct_missing, b$n_zero_variance, b$n_duplicate_samples, b$n_duplicate_features)))
      })

      outcome_note <- if (!is.null(o)) {
        if (identical(o$type, "categorical")) {
          counts_txt <- paste(sprintf("%s = %d", names(o$class_counts), as.integer(o$class_counts)), collapse = ", ")
          tagList(
            div(sprintf("Outcome \"%s\": %d classes (%s), n = %d matched.", o$column, o$n_classes, counts_txt, o$n)),
            if (isTRUE(o$imbalanced)) mi_warn("Class sizes are substantially imbalanced - prefer BER over overall error rate.")
          )
        } else div(sprintf("Outcome \"%s\" looks continuous (%d values) - DIABLO needs a categorical outcome.", o$column, o$n))
      } else div(class = "submodule-desc", "Select an outcome variable above to see its class breakdown.")

      box(
        width = NULL, title = "2. Data validation", status = "primary", solidHeader = FALSE,
        div(style = "display:flex; gap:12px; flex-wrap:wrap; margin-bottom:10px;", block_cards),
        div(style = "display:flex; gap:10px; flex-wrap:wrap; margin-bottom:10px;",
            mi_stat_card(v$n_blocks, "Omics blocks"),
            mi_stat_card(v$n_shared, "Matched samples across all blocks", ARTHOMIX_COLORS$aqua)),
        outcome_note,
        if (!isTRUE(v$reliable_matching)) mi_stop(v$mismatch_message) else mi_ok(sprintf("%d matched samples will be used for integration.", v$n_shared))
      )
    })

    diablo_state <- reactiveValues(result = NULL, error = NULL, submitted = FALSE)

    diablo_elig <- reactive({
      v <- val_for_blocks(input$d_blocks)
      if (is.null(v)) return(list(ok = FALSE, reason = "Select a dataset and at least one omics block above first."))
      o <- if (is.null(input$outcome_col)) NULL else mi_outcome_summary(mi_dataset()$sample_meta, input$outcome_col, v$shared_ids)
      mi_diablo_eligibility(v, o)
    })

    output$diablo_params_ui <- renderUI({
      d <- mi_dataset(); v <- mi_val()
      if (!isTRUE(d$ok) || is.null(v) || !isTRUE(v$ok)) return(box(width = NULL, title = "DIABLO parameters", status = "primary", solidHeader = FALSE, mi_warn("Select a valid dataset above first.")))
      elig <- diablo_elig()
      blocks <- v$block_labels
      v_sel <- val_for_blocks(input$d_blocks) %||% v
      n <- v_sel$n_shared
      loo_ok <- mi_diablo_loo_feasible(n)
      o_sel <- if (is.null(input$outcome_col)) NULL else mi_outcome_summary(mi_dataset()$sample_meta, input$outcome_col, v_sel$shared_ids)
      min_class_n <- if (!is.null(o_sel$class_counts)) min(o_sel$class_counts) else max(2, floor(n / 2))

      tagList(
        box(
          width = NULL, title = "DIABLO parameters", status = "primary", solidHeader = FALSE,
          if (!isTRUE(elig$ok)) mi_stop(elig$reason) else mi_ok("DIABLO is available for this dataset."),
          div(style = if (!isTRUE(elig$ok)) "opacity:0.5; pointer-events:none;" else NULL,
            h5("Data"),
            checkboxGroupInput(ns("d_blocks"), "Omics blocks", choices = blocks, selected = blocks),
            p(class = "submodule-desc", "Outcome variable is set once, above (Data selection) - it applies to both DIABLO and Compare."),
            hr(),
            h5("Components"),
            checkboxInput(ns("d_ncomp_auto"), "Tune the number of components with perf() on a non-sparse block.plsda (mixOmics DIABLO workflow; at least 3 repeats)", value = TRUE),
            numericInput(ns("d_ncomp"), "Number of components (ncomp)", value = max(mi_diablo_feasible_ncomp(o_sel$n_classes %||% 2, min_class_n)), min = 1, max = max(mi_diablo_feasible_ncomp(o_sel$n_classes %||% 2, min_class_n)), step = 1),
            p(class = "submodule-desc", sprintf("Feasible range for this dataset: 1-%d.", max(mi_diablo_feasible_ncomp(o_sel$n_classes %||% 2, min_class_n)))),
            hr(),
            h5("Feature selection"),
            uiOutput(ns("d_keepx_manual_ui")),
            p(class = "submodule-desc", "Features retained per omics block, per component (comma-separated)."),
            checkboxInput(ns("d_keepx_auto"), "Auto-tune keepX instead (mixOmics::tune.block.splsda() grid search - slower)", value = FALSE),
            hr(),
            h5("Block relationship (design)"),
            uiOutput(ns("d_design_ui")),
            p(class = "submodule-desc", "Cross-block weight in DIABLO's design matrix - mixOmics default is 0.1."),
            hr(),
            h5("Validation"),
            radioButtons(ns("d_validation_method"), "Method",
                         choices = c("M-fold CV" = "mfold", if (loo_ok) c("Leave-one-out" = "loo")), selected = "mfold", inline = TRUE),
            if (!loo_ok) p(class = "submodule-desc", sprintf("Leave-one-out is disabled (n = %d exceeds %d).", n, MI_DIABLO_LOO_MAX_N)),
            conditionalPanel(condition = sprintf("input['%s'] == 'mfold'", ns("d_validation_method")),
              numericInput(ns("d_folds"), "Number of folds", value = mi_diablo_feasible_folds(min_class_n), min = 2, max = mi_diablo_max_folds(min_class_n), step = 1),
              numericInput(ns("d_nrepeat"), "Repeats", value = mi_diablo_feasible_repeats(n), min = 1, max = 50, step = 1)
            ),
            hr(),
            h5("Prediction distance"),
            selectInput(ns("d_distance"), NULL, choices = c("Automatically selected during tuning" = "automatic", "centroids.dist" = "centroids.dist", "mahalanobis.dist" = "mahalanobis.dist", "max.dist" = "max.dist")),
            tags$details(tags$summary("Advanced parameters"),
              numericInput(ns("d_tol"), "Convergence tolerance", value = 1e-06, min = 1e-9, max = 1e-2),
              numericInput(ns("d_maxiter"), "Maximum iterations", value = 100, min = 10, max = 1000, step = 10),
              numericInput(ns("d_seed"), "Random seed", value = 1, min = 1)
            ),
            hr(),
            uiOutput(ns("d_summary_pre")),
            if (isTRUE(elig$ok)) div(
              if (isTRUE(input$d_keepx_auto)) mi_warn("Auto-tuning keepX (checked above) may take several minutes for high-dimensional datasets.") else NULL,
              actionButton(ns("d_run_btn"), "Run DIABLO", icon = icon("play"), class = "btn-primary btn-sm", width = "100%")),
            uiOutput(ns("d_run_status_ui"))
          )
        )
      )
    })

    output$d_keepx_manual_ui <- renderUI({
      v <- mi_val(); req(v)
      tagList(lapply(v$block_labels, function(b) textInput(ns(paste0("d_keepx_", make.names(b))), sprintf("%s keepX per component", b), value = "20,10")))
    })
    output$d_design_ui <- renderUI({
      blocks <- req(input$d_blocks)
      if (length(blocks) < 2) return(mi_warn("Select at least two blocks."))
      pairs <- utils::combn(blocks, 2, simplify = FALSE)
      tagList(lapply(pairs, function(p) sliderInput(ns(paste0("d_design_", make.names(p[1]), "_", make.names(p[2]))), sprintf("%s <-> %s", p[1], p[2]), min = 0, max = 1, value = 0.1, step = 0.05)))
    })

    d_params <- reactive({
      blocks <- input$d_blocks %||% character(0)
      design_custom <- NULL
      if (length(blocks) >= 2) {
        design_custom <- matrix(0.1, length(blocks), length(blocks), dimnames = list(blocks, blocks))
        pairs <- utils::combn(blocks, 2, simplify = FALSE)
        for (p in pairs) {
          val <- input[[paste0("d_design_", make.names(p[1]), "_", make.names(p[2]))]] %||% 0.1
          design_custom[p[1], p[2]] <- val; design_custom[p[2], p[1]] <- val
        }
      }
      keepx_manual <- NULL
      if (!isTRUE(input$d_keepx_auto)) {
        keepx_manual <- stats::setNames(lapply(blocks, function(b) {
          txt <- input[[paste0("d_keepx_", make.names(b))]] %||% "10"
          as.integer(trimws(strsplit(txt, ",")[[1]]))
        }), blocks)
      }
      list(
        design_mode = "custom", design_custom = design_custom,
        ncomp_mode = if (isTRUE(input$d_ncomp_auto %||% TRUE)) "tuned" else "manual", ncomp = input$d_ncomp,
        keepx_mode = if (isTRUE(input$d_keepx_auto)) "automatic" else "manual", keepx_manual = keepx_manual,
        validation_mode = "manual", validation_method = input$d_validation_method %||% "mfold",
        folds = input$d_folds, nrepeat = input$d_nrepeat, distance = input$d_distance %||% "automatic",
        seed = input$d_seed %||% 1
      )
    })

    output$d_summary_pre <- renderUI({
      v <- req(val_for_blocks(input$d_blocks)); p <- d_params()
      tags$div(class = "submodule-desc",
        tags$strong("Planned run: "), sprintf(
          "Blocks: %s | Samples: %d | Outcome: %s | Components: %s | keepX: %s | Validation: %s, %s-fold x %s repeats | Distance: %s",
          paste(input$d_blocks, collapse = " + "), v$n_shared, input$outcome_col %||% "-",
          if (identical(p$ncomp_mode, "tuned")) "Tuned by perf() (upper bound set above)" else p$ncomp %||% "-",
          if (identical(p$keepx_mode, "automatic")) "Auto-tuned (grid search, nested inside every CV fold for the reported performance)" else "Manual (set above)",
          if (identical(p$validation_method, "loo")) "Leave-one-out" else "M-fold CV", p$folds %||% "-", p$nrepeat %||% "-",
          if (identical(p$distance, "automatic")) "Auto-selected during tuning" else p$distance
        ))
    })

    run_diablo <- function() {
      d <- mi_dataset(); v <- mi_val()
      layers <- d$layers[input$d_blocks]
      outcome <- stats::setNames(d$sample_meta[[input$outcome_col]], rownames(d$sample_meta))
      mi_diablo_run(layers, outcome, v$shared_ids, params = d_params())
    }

    if (isTRUE(ARTHOMIX_ASYNC_AVAILABLE)) {
      diablo_task <- ExtendedTask$new(function(layers, outcome, ids, params) {
        promises::future_promise(mi_diablo_run(layers, outcome, ids, params), seed = TRUE)
      })
      observeEvent(input$d_run_btn, {
        v <- req(val_for_blocks(input$d_blocks)); d <- req(mi_dataset())
        validate(need(isTRUE(diablo_elig()$ok), diablo_elig()$reason))
        layers <- d$layers[input$d_blocks]
        outcome <- stats::setNames(d$sample_meta[[input$outcome_col]], rownames(d$sample_meta))
        diablo_state$error <- NULL
        diablo_state$result <- NULL
        diablo_state$submitted <- TRUE
        diablo_state$outcome_used <- outcome
        diablo_state$outcome_col_used <- input$outcome_col
        diablo_state$preselection <- mi_presel()
        p <- d_params()
        ids <- v$shared_ids
        session$onFlushed(function() diablo_task$invoke(layers, outcome, ids, p), once = TRUE)
      })
      observe({
        res <- tryCatch(diablo_task$result(), error = function(e) e)
        if (inherits(res, "shiny.silent.error")) return()
        diablo_state$submitted <- FALSE
        if (inherits(res, "error")) { diablo_state$error <- conditionMessage(res); return() }
        if (!isTRUE(res$ok)) { diablo_state$error <- res$error; return() } else { diablo_state$result <- res }
      })
      diablo_running <- reactive(identical(diablo_task$status(), "running") || isTRUE(diablo_state$submitted))
    } else {
      observeEvent(input$d_run_btn, {
        validate(need(isTRUE(diablo_elig()$ok), diablo_elig()$reason))
        showNotification("Running DIABLO synchronously - the app will be briefly unresponsive.", type = "message", duration = 5)
        diablo_state$outcome_used <- stats::setNames(mi_dataset()$sample_meta[[input$outcome_col]], rownames(mi_dataset()$sample_meta))
        diablo_state$outcome_col_used <- input$outcome_col
        diablo_state$preselection <- mi_presel()
        res <- run_diablo()
        diablo_state$error <- if (!isTRUE(res$ok)) res$error else NULL
        if (isTRUE(res$ok)) diablo_state$result <- res
      })
      diablo_running <- reactive(FALSE)
    }

    observe({
      if (isTRUE(diablo_running())) {
        shinyjs::disable(ns("d_run_btn"))
        shinyjs::html(ns("d_run_btn"), as.character(tagList(icon("spinner", class = "fa-spin"), " Running DIABLO...")))
      } else {
        shinyjs::enable(ns("d_run_btn"))
        shinyjs::html(ns("d_run_btn"), as.character(tagList(icon("play"), " Run DIABLO")))
      }
    })

    output$d_run_status_ui <- renderUI({
      if (!isTRUE(input$d_run_btn > 0)) return(NULL)
      if (isTRUE(diablo_running())) return(div(class = "empty-note", icon("spinner", class = "fa-spin"), " Running DIABLO - see the results panel once this finishes."))
      if (!is.null(diablo_state$error)) return(mi_stop(diablo_state$error))
      if (!is.null(diablo_state$result)) return(mi_ok("Finished - see the results panel to the right."))
      NULL
    })

    output$diablo_results_ui <- renderUI({
      if (!isTRUE(input$d_run_btn > 0)) return(multi_empty_state("Set parameters and click \"Run DIABLO\" to see results here."))
      if (isTRUE(diablo_running())) return(div(class = "empty-note", icon("spinner", class = "fa-spin"), " Running DIABLO - the rest of the app stays usable while this runs."))
      if (!is.null(diablo_state$error)) return(mi_stop(diablo_state$error))
      res <- diablo_state$result
      if (is.null(res)) return(multi_empty_state())
      perf_sum <- mi_diablo_performance_summary(res)
      sel <- mi_diablo_selected_features_df(res$fit)
      scores_df <- mi_diablo_sample_scores_df(res$fit, diablo_state$outcome_used)
      p <- res$params
      presel <- diablo_state$preselection
      keepx_txt <- paste(sprintf("%s: %s", names(p$keepX), vapply(p$keepX, paste, character(1), collapse = ",")), collapse = " | ")

      tagList(
        box(width = NULL, title = "Actual parameters used", status = "primary", solidHeader = FALSE,
            tags$ul(
              tags$li(sprintf("Components: %d (%s)", p$ncomp, if (identical(p$ncomp_mode, "tuned")) p$ncomp_note %||% "tuned" else "set manually")),
              tags$li(sprintf("keepX per block: %s", keepx_txt)),
              tags$li(sprintf("Block relationship: %s", p$design_mode)),
              tags$li(sprintf("Prediction distance: %s%s", p$distance, if (identical(p$distance_mode, "automatic")) " (auto-selected)" else "")),
              tags$li(sprintf("Validation: %s, %d-fold x %d repeat(s)", p$validation_method, p$folds, p$nrepeat)),
              tags$li(sprintf("Reported error rates and AUROC: %s", perf_sum$error_source %||% "-")),
              if (isTRUE(p$loo_downgraded)) tags$li(mi_warn("Leave-one-out was requested but this dataset is too large for it - M-fold CV was used instead."))
            )),
        box(width = NULL, title = "Model", status = "primary", solidHeader = FALSE,
            div(style = "display:flex; gap:10px; flex-wrap:wrap;",
                mi_stat_card("Valid", "Model status", ARTHOMIX_COLORS$aqua),
                mi_stat_card(p$n_samples, "Samples"), mi_stat_card(length(p$blocks), "Blocks"), mi_stat_card(p$ncomp, "Components"))),
        box(width = NULL, title = mi_metric_label("Performance (cross-validated)", !is.null(presel), "Performance (cross-validated)"), status = "primary", solidHeader = FALSE,
            mi_preselection_warning_ui(presel),
            if (is.null(perf_sum)) mi_warn("Performance could not be computed for this configuration.") else tagList(
              div(style = "display:flex; gap:10px; flex-wrap:wrap;",
                  mi_stat_card(sprintf("%.3f", perf_sum$ber), "Balanced error rate (BER)"),
                  mi_stat_card(sprintf("%.3f", perf_sum$overall_error), "Overall error rate")),
              multi_plot_or_empty(function() mi_diablo_error_bar_plot(perf_sum), ns("d_error_plot"), height = "260px"),
              div(class = "table-toolbar", downloadButton(ns("d_dl_error_png"), "Download plot (PNG)", class = "btn-sm")),
              if (!is.null(perf_sum$auc)) tagList(h5(mi_metric_label("AUROC (pooled out-of-fold predictions, per-fold refits; DeLong 95% CI)", !is.null(presel), "AUROC (DeLong 95% CI)")), DT::dataTableOutput(ns("d_auc_table")))
            )),
        box(width = NULL, title = "Selected multi-omics features", status = "primary", solidHeader = FALSE,
            if (is.null(sel)) mi_warn("No features were selected.") else tagList(
              multi_plot_or_empty(function() multi_diablo_panel_plot(mi_diablo_panel_df_for_plot(sel, 1)), ns("d_panel_plot"), height = "380px"),
              div(class = "table-toolbar", downloadButton(ns("d_dl_panel_png"), "Download plot (PNG)", class = "btn-sm")),
              DT::dataTableOutput(ns("d_selected_table")),
              div(class = "table-toolbar", downloadButton(ns("d_dl_selected"), "Download selected features (CSV)", class = "btn-sm"))
            )),
        box(width = NULL, title = "Sample plot", status = "primary", solidHeader = FALSE,
            multi_plot_or_empty(function() multi_diablo_score_plot(scores_df), ns("d_score_plot"), height = "320px"),
            div(class = "table-toolbar", downloadButton(ns("d_dl_score_png"), "Download plot (PNG)", class = "btn-sm"))),
        box(width = NULL, title = "Variance explained (within block)", status = "primary", solidHeader = FALSE,
            multi_plot_or_empty(function() multi_diablo_variance_plot(multi_diablo_variance_df(res$fit)), ns("d_variance_plot"), height = "300px"),
            div(class = "table-toolbar", downloadButton(ns("d_dl_variance_png"), "Download plot (PNG)", class = "btn-sm"))),
        if (length(p$blocks) >= 2) box(width = NULL, title = "Correlation between selected variables across blocks", status = "primary", solidHeader = FALSE,
            fluidRow(column(6, selectInput(ns("d_corr_a"), "Block A", choices = p$blocks, selected = p$blocks[1])),
                     column(6, selectInput(ns("d_corr_b"), "Block B", choices = p$blocks, selected = p$blocks[min(2, length(p$blocks))]))),
            uiOutput(ns("d_corr_plot_ui"))),
        box(width = NULL, title = "Feature-selection stability", status = "primary", solidHeader = FALSE, uiOutput(ns("d_stability_ui")))
      )
    })

    output$d_auc_table <- DT::renderDataTable({
      req(diablo_state$result)
      DT::datatable(mi_diablo_performance_summary(diablo_state$result)$auc, rownames = FALSE, options = list(dom = "t"), class = "stripe hover compact")
    })
    output$d_selected_table <- DT::renderDataTable({
      req(diablo_state$result)
      DT::datatable(mi_diablo_selected_features_df(diablo_state$result$fit), rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE), class = "stripe hover compact")
    })
    output$d_dl_selected <- downloadHandler(function() "diablo_selected_features.csv", function(file) utils::write.csv(mi_diablo_selected_features_df(diablo_state$result$fit), file, row.names = FALSE))

    output$d_error_plot <- multi_render_plotly(function() {
      res <- req(diablo_state$result)
      perf_sum <- mi_diablo_performance_summary(res)
      req(perf_sum)
      mi_diablo_error_bar_plot(perf_sum)
    })
    output$d_dl_error_png <- multi_png_download(function() {
      res <- req(diablo_state$result)
      perf_sum <- mi_diablo_performance_summary(res)
      req(perf_sum)
      mi_diablo_error_bar_plot(perf_sum)
    }, function() "diablo_error_rate.png")
    output$d_panel_plot <- multi_render_plotly(function() {
      res <- req(diablo_state$result)
      sel <- req(mi_diablo_selected_features_df(res$fit))
      multi_diablo_panel_plot(mi_diablo_panel_df_for_plot(sel, 1))
    })
    output$d_dl_panel_png <- multi_png_download(function() {
      res <- req(diablo_state$result)
      sel <- req(mi_diablo_selected_features_df(res$fit))
      multi_diablo_panel_plot(mi_diablo_panel_df_for_plot(sel, 1))
    }, function() "diablo_selected_features.png")
    output$d_score_plot <- multi_render_plotly(function() {
      res <- req(diablo_state$result)
      multi_diablo_score_plot(mi_diablo_sample_scores_df(res$fit, diablo_state$outcome_used))
    })
    output$d_dl_score_png <- multi_png_download(function() {
      res <- req(diablo_state$result)
      multi_diablo_score_plot(mi_diablo_sample_scores_df(res$fit, diablo_state$outcome_used))
    }, function() "diablo_sample_scores.png")
    output$d_variance_plot <- multi_render_plotly(function() {
      res <- req(diablo_state$result)
      multi_diablo_variance_plot(multi_diablo_variance_df(res$fit))
    })
    output$d_dl_variance_png <- multi_png_download(function() {
      res <- req(diablo_state$result)
      multi_diablo_variance_plot(multi_diablo_variance_df(res$fit))
    }, function() "diablo_variance_explained.png")

    output$d_corr_plot_ui <- renderUI({
      req(diablo_state$result, input$d_corr_a, input$d_corr_b, input$d_corr_a != input$d_corr_b)
      v <- mi_val(); d <- mi_dataset()
      sel <- mi_diablo_selected_features_df(diablo_state$result$fit)
      corr <- mi_diablo_selected_correlation_data(d$layers, sel, input$d_corr_a, input$d_corr_b, v$shared_ids)
      if (!isTRUE(corr$ok)) return(mi_warn(corr$error))
      tagList(
        multi_plot_or_empty(function() multi_live_correlation_heatmap_plot(corr$df), ns("d_corr_plot"), height = "420px"),
        div(class = "table-toolbar", downloadButton(ns("d_dl_corr_png"), "Download plot (PNG)", class = "btn-sm"))
      )
    })
    output$d_corr_plot <- multi_render_plotly(function() {
      req(diablo_state$result, input$d_corr_a, input$d_corr_b, input$d_corr_a != input$d_corr_b)
      v <- mi_val(); d <- mi_dataset()
      sel <- mi_diablo_selected_features_df(diablo_state$result$fit)
      corr <- mi_diablo_selected_correlation_data(d$layers, sel, input$d_corr_a, input$d_corr_b, v$shared_ids)
      req(isTRUE(corr$ok))
      multi_live_correlation_heatmap_plot(corr$df)
    })
    output$d_dl_corr_png <- multi_png_download(function() {
      req(diablo_state$result, input$d_corr_a, input$d_corr_b, input$d_corr_a != input$d_corr_b)
      v <- mi_val(); d <- mi_dataset()
      sel <- mi_diablo_selected_features_df(diablo_state$result$fit)
      corr <- mi_diablo_selected_correlation_data(d$layers, sel, input$d_corr_a, input$d_corr_b, v$shared_ids)
      req(isTRUE(corr$ok))
      multi_live_correlation_heatmap_plot(corr$df)
    }, function() sprintf("diablo_correlation_%s_vs_%s.png", make.names(input$d_corr_a %||% "A"), make.names(input$d_corr_b %||% "B")))
    output$d_stability_ui <- renderUI({
      res <- req(diablo_state$result)
      stab <- mi_diablo_stability_df(res, block = res$params$blocks[1], comp = 1)
      if (is.null(stab)) return(mi_warn("Feature-selection stability is not available for this configuration (needs more than one CV repeat)."))
      DT::dataTableOutput(ns("d_stability_table"))
    })
    output$d_stability_table <- DT::renderDataTable({
      res <- req(diablo_state$result)
      DT::datatable(mi_diablo_stability_df(res, block = res$params$blocks[1], comp = 1), rownames = FALSE, options = list(pageLength = 10), class = "stripe hover compact")
    })

    snf_state <- reactiveValues(result = NULL, error = NULL, submitted = FALSE, layers_used = NULL, sample_meta = NULL, dataset_label = NULL)

    snf_elig <- reactive({
      v <- val_for_blocks(input$s_blocks)
      if (is.null(v)) return(list(ok = FALSE, reason = "Select a dataset and at least one omics block above first."))
      mi_snf_eligibility(v)
    })

    output$snf_params_ui <- renderUI({
      d <- mi_dataset(); v <- mi_val()
      if (!isTRUE(d$ok) || is.null(v) || !isTRUE(v$ok)) return(box(width = NULL, title = "SNF parameters", status = "primary", solidHeader = FALSE, mi_warn("Select a valid dataset above first.")))
      elig <- snf_elig()
      blocks <- v$block_labels
      v_sel <- val_for_blocks(input$s_blocks) %||% v
      n <- v_sel$n_shared
      k_range <- mi_snf_feasible_k_range(n)

      box(
        width = NULL, title = "SNF parameters", status = "primary", solidHeader = FALSE,
        if (!isTRUE(elig$ok)) mi_stop(elig$reason) else mi_ok("SNF is available for this dataset."),
        h5("Data"),
        checkboxGroupInput(ns("s_blocks"), "Omics blocks", choices = blocks, selected = blocks),
        hr(),
        h5("Preprocessing"),
        checkboxInput(ns("s_standardize"), "Standardize each block (z-score)", value = TRUE),
        p(class = "submodule-desc", "Missing values (per block, matched samples):"),
        uiOutput(ns("s_missing_ui")),
        hr(),
        h5("K - Nearest neighbors"),
        numericInput(ns("s_k"), NULL, value = k_range$default, min = 2, max = k_range$max, step = 1),
        p(class = "submodule-desc", sprintf("Must be smaller than the number of matched samples (%d). Feasible range: %d–%d.", n, k_range$min, k_range$max)),
        checkboxInput(ns("s_k_auto"), "Auto-tune K instead (grid search, scored by fused-network silhouette - slower)", value = FALSE),
        hr(),
        h5("Alpha - Similarity scaling"),
        sliderInput(ns("s_alpha"), NULL, min = MI_SNF_ALPHA_RANGE$min, max = MI_SNF_ALPHA_RANGE$max, value = MI_SNF_ALPHA_RANGE$default, step = 0.05),
        p(class = "submodule-desc", "Scaling parameter for similarity-network construction."),
        checkboxInput(ns("s_alpha_auto"), "Auto-tune Alpha instead (grid search - slower)", value = FALSE),
        hr(),
        h5("T - Fusion iterations"),
        numericInput(ns("s_t"), NULL, value = MI_SNF_T_CANDIDATES[2], min = 5, max = 100, step = 5),
        p(class = "submodule-desc", "Number of network-fusion iterations."),
        checkboxInput(ns("s_t_auto"), sprintf("Auto-converge T instead (stops early once the fused network stabilizes, searched %d–%d)", MI_SNF_T_CANDIDATES[1], max(MI_SNF_T_CANDIDATES)), value = FALSE),
        hr(),
        h5("Number of clusters"),
        numericInput(ns("s_n_clusters"), "Number of clusters", value = 2, min = 2, max = min(6, n - 1), step = 1),
        checkboxInput(ns("s_cluster_auto"), sprintf("Auto-estimate instead (eigengap on the fused network, searched 2–%d)", min(6, n - 1)), value = FALSE),
        hr(),
        h5("Clustering technique"),
        selectInput(ns("s_cluster_method"), NULL, choices = MI_SNF_CLUSTER_METHODS, selected = "spectral"),
        p(class = "submodule-desc", "Partitions the same fused network; does not affect SNF fusion itself."),
        hr(),
        h5("Reproducibility"),
        numericInput(ns("s_seed"), "Random seed", value = 1, min = 1),
        tags$details(tags$summary("Advanced: network diagnostics"),
                      checkboxInput(ns("s_show_diagnostics"), "Show individual/fused network diagnostics after running", value = TRUE)),
        hr(),
        uiOutput(ns("s_summary_pre")),
        if (isTRUE(elig$ok)) div(
          if (isTRUE(input$s_k_auto) || isTRUE(input$s_alpha_auto) || isTRUE(input$s_t_auto)) mi_warn("Auto-tuning K/alpha/T (checked above) may take a little longer on high-dimensional datasets.") else NULL,
          actionButton(ns("s_run_btn"), "Run SNF", icon = icon("play"), class = "btn-primary btn-sm", width = "100%")),
        uiOutput(ns("s_run_status_ui"))
      )
    })

    output$s_missing_ui <- renderUI({
      v <- req(val_for_blocks(input$s_blocks))
      rows <- lapply(names(v$per_block), function(nm) {
        b <- v$per_block[[nm]]
        sprintf("%s: %.1f%%", nm, if (isTRUE(b$ok)) b$pct_missing else NA)
      })
      any_missing <- any(vapply(v$per_block, function(b) isTRUE(b$ok) && b$n_missing > 0, logical(1)))
      tagList(
        tags$ul(lapply(rows, tags$li)),
        if (any_missing) mi_stop("SNF requires complete data - resolve missing values on the Dataset Workspace tab first.")
        else mi_ok("No missing values detected in the selected blocks.")
      )
    })

    output$s_summary_pre <- renderUI({
      v <- req(val_for_blocks(input$s_blocks))
      tags$div(class = "submodule-desc", tags$strong("Planned run: "), sprintf(
        "Blocks: %s | Samples: %d | K: %s | Alpha: %s | T: %s | Clusters: %s | Technique: %s | Seed: %s",
        paste(input$s_blocks, collapse = " + "), v$n_shared,
        if (isTRUE(input$s_k_auto)) sprintf("Auto-tuned (starting near %s)", input$s_k) else input$s_k,
        if (isTRUE(input$s_alpha_auto)) sprintf("Auto-tuned (starting near %.2f)", input$s_alpha %||% MI_SNF_ALPHA_RANGE$default) else input$s_alpha,
        if (isTRUE(input$s_t_auto)) sprintf("Auto-converged (up to %d)", max(MI_SNF_T_CANDIDATES)) else input$s_t,
        if (isTRUE(input$s_cluster_auto)) "Auto-estimated (eigengap)" else input$s_n_clusters,
        names(MI_SNF_CLUSTER_METHODS)[MI_SNF_CLUSTER_METHODS == (input$s_cluster_method %||% "spectral")],
        input$s_seed %||% 1
      ))
    })

    s_params <- reactive(list(
      standardize = isTRUE(input$s_standardize %||% TRUE),
      k_mode = if (isTRUE(input$s_k_auto)) "automatic" else "manual",
      alpha_mode = if (isTRUE(input$s_alpha_auto)) "automatic" else "manual",
      t_mode = if (isTRUE(input$s_t_auto)) "automatic" else "manual",
      k = input$s_k, alpha = input$s_alpha, t = input$s_t,
      cluster_mode = if (isTRUE(input$s_cluster_auto)) "automatic" else "manual", n_clusters = input$s_n_clusters,
      cluster_method = input$s_cluster_method %||% "spectral",
      seed = input$s_seed %||% 1
    ))

    run_snf <- function() {
      d <- mi_dataset()
      v <- val_for_blocks(input$s_blocks)
      layers <- lapply(d$layers[input$s_blocks], function(m) m[v$shared_ids, , drop = FALSE])
      mi_snf_run(layers, params = s_params())
    }

    if (isTRUE(ARTHOMIX_ASYNC_AVAILABLE)) {
      snf_task <- ExtendedTask$new(function(layers, params) promises::future_promise(mi_snf_run(layers, params), seed = TRUE))
      observeEvent(input$s_run_btn, {
        validate(need(isTRUE(snf_elig()$ok), snf_elig()$reason))
        d <- req(mi_dataset()); v <- req(val_for_blocks(input$s_blocks))
        layers <- lapply(d$layers[input$s_blocks], function(m) m[v$shared_ids, , drop = FALSE])
        snf_state$error <- NULL
        snf_state$result <- NULL
        snf_state$submitted <- TRUE
        snf_state$layers_used <- layers; snf_state$sample_meta <- d$sample_meta; snf_state$dataset_label <- d$label; snf_state$preselection <- mi_presel()
        p <- s_params()
        session$onFlushed(function() snf_task$invoke(layers, p), once = TRUE)
      })
      observe({
        res <- tryCatch(snf_task$result(), error = function(e) e)
        if (inherits(res, "shiny.silent.error")) return()
        snf_state$submitted <- FALSE
        if (inherits(res, "error")) { snf_state$error <- conditionMessage(res); return() }
        if (!isTRUE(res$ok)) { snf_state$error <- res$error; return() } else { snf_state$result <- res }
      })
      snf_running <- reactive(identical(snf_task$status(), "running") || isTRUE(snf_state$submitted))
    } else {
      observeEvent(input$s_run_btn, {
        validate(need(isTRUE(snf_elig()$ok), snf_elig()$reason))
        showNotification("Running SNF synchronously (future/promises not installed).", type = "message", duration = 5)
        d <- req(mi_dataset()); v <- req(val_for_blocks(input$s_blocks))
        snf_state$layers_used <- lapply(d$layers[input$s_blocks], function(m) m[v$shared_ids, , drop = FALSE]); snf_state$sample_meta <- d$sample_meta; snf_state$dataset_label <- d$label; snf_state$preselection <- mi_presel()
        res <- run_snf()
        snf_state$error <- if (!isTRUE(res$ok)) res$error else NULL
        if (isTRUE(res$ok)) snf_state$result <- res
      })
      snf_running <- reactive(FALSE)
    }

    observe({
      if (isTRUE(snf_running())) {
        shinyjs::disable(ns("s_run_btn"))
        shinyjs::html(ns("s_run_btn"), as.character(tagList(icon("spinner", class = "fa-spin"), " Running SNF...")))
      } else {
        shinyjs::enable(ns("s_run_btn"))
        shinyjs::html(ns("s_run_btn"), as.character(tagList(icon("play"), " Run SNF")))
      }
    })

    output$s_run_status_ui <- renderUI({
      if (!isTRUE(input$s_run_btn > 0)) return(NULL)
      if (isTRUE(snf_running())) return(div(class = "empty-note", icon("spinner", class = "fa-spin"), " Running SNF - see the results panel once this finishes."))
      if (!is.null(snf_state$error)) return(mi_stop(snf_state$error))
      if (!is.null(snf_state$result)) return(mi_ok("Finished - see the results panel to the right."))
      NULL
    })

    output$snf_results_ui <- renderUI({
      if (!isTRUE(input$s_run_btn > 0)) return(multi_empty_state("Set parameters and click \"Run SNF\" to see results here."))
      if (isTRUE(snf_running())) return(div(class = "empty-note", icon("spinner", class = "fa-spin"), " Running SNF - the rest of the app stays usable while this runs."))
      if (!is.null(snf_state$error)) return(mi_stop(snf_state$error))
      res <- snf_state$result
      if (is.null(res)) return(multi_empty_state())
      p <- res$params
      cl_tab <- table(res$clusters)

      tagList(
        box(width = NULL, title = "Actual parameters used", status = "primary", solidHeader = FALSE,
            tags$ul(
              tags$li(sprintf("K: %d (%s)", p$k, p$k_mode)), tags$li(sprintf("Alpha: %.2f (%s)", p$alpha, p$alpha_mode)), tags$li(sprintf("T: %d (%s)", p$t, p$t_mode)),
              tags$li(sprintf("Clusters: %d (%s)", p$n_clusters, p$cluster_mode)),
              tags$li(sprintf("Clustering technique: %s", names(MI_SNF_CLUSTER_METHODS)[MI_SNF_CLUSTER_METHODS == (p$cluster_method %||% "spectral")])),
              tags$li(sprintf("Standardized: %s", p$standardize)),
              tags$li(sprintf("Random seed: %s", p$seed %||% "-"))
            )),
        box(width = NULL, title = "Fused network", status = "primary", solidHeader = FALSE,
            multi_plot_or_empty(function() mi_snf_fused_heatmap(res$W, res$clusters), ns("s_heatmap"), height = "420px"),
            div(class = "table-toolbar", downloadButton(ns("s_dl_heatmap_png"), "Download plot (PNG)", class = "btn-sm"))),
        box(width = NULL, title = "Clusters", status = "primary", solidHeader = FALSE,
            div(style = "display:flex; gap:10px; flex-wrap:wrap;", lapply(names(cl_tab), function(cl) mi_stat_card(cl_tab[[cl]], sprintf("Cluster %s", cl)))),
            DT::dataTableOutput(ns("s_assign_table")),
            div(class = "table-toolbar", downloadButton(ns("s_dl_assign"), "Download cluster assignments (CSV)", class = "btn-sm"))),
        box(width = NULL, title = "Cluster visualization", status = "primary", solidHeader = FALSE,
            multi_plot_or_empty(function() mi_snf_pca_cluster_plot(mi_dataset()$layers[input$s_blocks], res$clusters), ns("s_pca_plot"), height = "380px"),
            div(class = "table-toolbar", downloadButton(ns("s_dl_pca_png"), "Download plot (PNG)", class = "btn-sm"))),
        box(width = NULL, title = "Cluster quality", status = "primary", solidHeader = FALSE,
            multi_plot_or_empty(function() mi_snf_cluster_estimate_plot(res$cluster_estimate), ns("s_estimate_plot"), height = "260px"),
            div(class = "table-toolbar", downloadButton(ns("s_dl_estimate_png"), "Download plot (PNG)", class = "btn-sm"))),
        if (isTRUE(input$s_show_diagnostics)) box(width = NULL, title = "Network concordance (with fused network)", status = "primary", solidHeader = FALSE,
            p(class = "submodule-desc", "Network-agreement metric between each block's clustering and the fused clustering, not predictive accuracy."),
            DT::dataTableOutput(ns("s_concordance_table"))),
        uiOutput(ns("s_posthoc_ui"))
      )
    })

    output$s_heatmap <- multi_render_plotly(function() {
      res <- req(snf_state$result)
      mi_snf_fused_heatmap(res$W, res$clusters)
    })
    output$s_dl_heatmap_png <- multi_png_download(function() {
      res <- req(snf_state$result)
      mi_snf_fused_heatmap(res$W, res$clusters)
    }, function() "snf_fused_network.png")
    output$s_pca_plot <- multi_render_plotly(function() {
      res <- req(snf_state$result)
      mi_snf_pca_cluster_plot(mi_dataset()$layers[input$s_blocks], res$clusters)
    })
    output$s_dl_pca_png <- multi_png_download(function() {
      res <- req(snf_state$result)
      mi_snf_pca_cluster_plot(mi_dataset()$layers[input$s_blocks], res$clusters)
    }, function() "snf_cluster_pca.png")
    output$s_estimate_plot <- multi_render_plotly(function() {
      res <- req(snf_state$result)
      mi_snf_cluster_estimate_plot(res$cluster_estimate)
    })
    output$s_dl_estimate_png <- multi_png_download(function() {
      res <- req(snf_state$result)
      mi_snf_cluster_estimate_plot(res$cluster_estimate)
    }, function() "snf_cluster_quality.png")

    output$s_assign_table <- DT::renderDataTable({
      res <- req(snf_state$result)
      DT::datatable(data.frame(sample = names(res$clusters), cluster = as.integer(res$clusters)), rownames = FALSE, options = list(pageLength = 15), class = "stripe hover compact")
    })
    output$s_dl_assign <- downloadHandler(function() "snf_cluster_assignments.csv", function(file) {
      res <- req(snf_state$result)
      utils::write.csv(data.frame(sample = names(res$clusters), cluster = as.integer(res$clusters)), file, row.names = FALSE)
    })
    output$s_concordance_table <- DT::renderDataTable({
      res <- req(snf_state$result)
      conc <- mi_snf_concordance(res)
      if (is.null(conc)) return(DT::datatable(data.frame(Note = "Not available for this configuration.")))
      DT::datatable(conc, rownames = FALSE, options = list(dom = "t"), class = "stripe hover compact")
    })

    snf_posthoc <- reactive({
      res <- req(snf_state$result); d <- mi_dataset(); v <- mi_val()
      req(!is.null(d$sample_meta), !is.null(input$outcome_col), input$outcome_col %in% colnames(d$sample_meta))
      outcome <- stats::setNames(d$sample_meta[[input$outcome_col]], rownames(d$sample_meta))
      mi_snf_posthoc_outcome(res, outcome, v$shared_ids)
    })

    output$s_posthoc_ui <- renderUI({
      res <- req(snf_state$result); d <- mi_dataset()
      if (is.null(d$sample_meta) || is.null(input$outcome_col) || !input$outcome_col %in% colnames(d$sample_meta)) {
        return(box(width = NULL, title = "Post-hoc outcome evaluation", status = "primary", solidHeader = FALSE, multi_empty_state("No outcome variable selected - post-hoc evaluation is optional and skipped.")))
      }
      ph <- tryCatch(snf_posthoc(), error = function(e) NULL)
      box(width = NULL, title = "Post-hoc outcome evaluation", status = "primary", solidHeader = FALSE,
          mi_preselection_warning_ui(mi_presel()),
          p(class = "submodule-desc", tags$strong("Post-hoc evaluation, not SNF prediction accuracy"),
            if (is.null(mi_presel())) " - clusters were formed without the outcome; this checks whether they line up with it."
            else " - the clustering algorithm did not see the outcome, but the features it clustered on were chosen with it, so agreement with the outcome is expected by construction."),
          if (is.null(ph)) mi_warn("Not enough matched samples with a valid outcome for this comparison.") else tagList(
            verbatimTextOutput(ns("s_posthoc_table")),
            div(style = "display:flex; gap:10px; flex-wrap:wrap;",
                mi_stat_card(sprintf("%.3f", ph$nmi), mi_metric_label("NMI (cluster vs. outcome)", !is.null(mi_presel()))),
                mi_stat_card(sprintf("%.3f", ph$ari), mi_metric_label("Adjusted Rand Index", !is.null(mi_presel()))),
                mi_stat_card(sprintf("%.3g", ph$fisher_p), mi_metric_label("Fisher's exact p", !is.null(mi_presel()))))
          ))
    })
    output$s_posthoc_table <- renderPrint(print(req(snf_posthoc())$table))

    output$compare_ui <- renderUI({
      tagList(
        box(width = NULL, title = "Supervised: DIABLO vs. single-omics", status = "primary", solidHeader = FALSE,
            p(class = "submodule-desc", "Single-omics baselines: elastic-net per view, same samples and outcome as the DIABLO run."),
            if (is.null(diablo_state$result)) multi_empty_state("Run DIABLO first (DIABLO tab).")
            else tagList(actionButton(ns("c_run_supervised"), "Run Comparison", icon = icon("play"), class = "btn-primary btn-sm"), uiOutput(ns("c_supervised_ui")))
        ),
        box(width = NULL, title = "Unsupervised: SNF vs. single-omics clustering", status = "primary", solidHeader = FALSE,
            p(class = "submodule-desc", "Per-block clustering vs. fused SNF clustering, compared by NMI/ARI - agreement metrics, not accuracy."),
            if (is.null(snf_state$result)) multi_empty_state("Run SNF first (SNF tab).")
            else tagList(actionButton(ns("c_run_unsupervised"), "Run Comparison", icon = icon("play"), class = "btn-primary btn-sm"), uiOutput(ns("c_unsupervised_ui")))
        )
      )
    })

    c_supervised <- eventReactive(input$c_run_supervised, {
      if (!identical(input$outcome_col, diablo_state$outcome_col_used)) {
        return(list(ok = FALSE, error = sprintf(
          "The outcome variable has changed since DIABLO was run (fit on \"%s\", now \"%s\" is selected). Re-run DIABLO on the current outcome before comparing.",
          diablo_state$outcome_col_used %||% "-", input$outcome_col %||% "-")))
      }
      d <- mi_dataset(); v <- mi_val()
      outcome <- stats::setNames(d$sample_meta[[input$outcome_col]], rownames(d$sample_meta))
      out <- mi_compare_supervised(d$layers[diablo_state$result$params$blocks], outcome, v$shared_ids, diablo_state$result)
      ## either the DIABLO run or the single-omics baselines used an outcome-selected panel
      out$preselection <- mi_presel() %||% diablo_state$preselection
      out
    }, ignoreInit = TRUE)
    output$c_supervised_ui <- renderUI({
      res <- tryCatch(c_supervised(), error = function(e) NULL)
      if (is.null(res)) return(NULL)
      if (!isTRUE(res$ok)) return(mi_stop(res$error))
      tagList(
        mi_preselection_warning_ui(res$preselection),
        if (!is.null(res$preselection)) h5(mi_metric_label("", TRUE, "DIABLO vs. single-omics performance")),
        multi_plot_or_empty(function() mi_compare_bar_plot(res$table), ns("c_sup_plot"), height = "260px"),
        div(class = "table-toolbar", downloadButton(ns("c_dl_sup_png"), "Download plot (PNG)", class = "btn-sm")),
        DT::dataTableOutput(ns("c_sup_table")),
        p(class = "submodule-desc", tags$em(res$note))
      )
    })
    output$c_sup_plot <- multi_render_plotly(function() {
      mi_compare_bar_plot(req(c_supervised())$table)
    })
    output$c_dl_sup_png <- multi_png_download(function() {
      mi_compare_bar_plot(req(c_supervised())$table)
    }, function() "compare_supervised_vs_single_omics.png")
    output$c_sup_table <- DT::renderDataTable({
      DT::datatable(req(c_supervised())$table, rownames = FALSE, options = list(dom = "t"), class = "stripe hover compact")
    })

    c_unsupervised <- eventReactive(input$c_run_unsupervised, {
      mi_compare_unsupervised(snf_state$result)
    }, ignoreInit = TRUE)
    output$c_unsupervised_ui <- renderUI({
      res <- tryCatch(c_unsupervised(), error = function(e) NULL)
      if (is.null(res)) return(NULL)
      if (!isTRUE(res$ok)) return(mi_stop(res$error))
      DT::dataTableOutput(ns("c_unsup_table"))  # block-vs-fused agreement only; no outcome involved
    })
    output$c_unsup_table <- DT::renderDataTable({
      DT::datatable(req(c_unsupervised())$table, rownames = FALSE, options = list(dom = "t"), class = "stripe hover compact")
    })

    ss_state <- reactiveValues(result = NULL, error = NULL, submitted = FALSE)

    ss_sex_col <- reactive({
      d <- mi_dataset()
      if (!isTRUE(d$ok) || is.null(d$sample_meta)) return(NULL)
      cands <- multi_sex_candidates(d$sample_meta)
      if (length(cands) == 0) NULL else cands[1]
    })

    ss_covariate_choices <- reactive({
      d <- mi_dataset()
      if (!isTRUE(d$ok) || is.null(d$sample_meta)) return(character(0))
      setdiff(colnames(d$sample_meta), c(input$outcome_col, ss_sex_col()))
    })

    output$ss_block_role_ui <- renderUI({
      v <- req(mi_val())
      blocks <- v$block_labels
      if (length(blocks) < 2) return(mi_warn("This engine needs at least two omics blocks (expression + methylation)."))
      guess_e <- Find(function(nm) grepl("transcript|express|rna", nm, ignore.case = TRUE), blocks) %||% blocks[1]
      guess_m <- Find(function(nm) grepl("methyl", nm, ignore.case = TRUE), blocks) %||% blocks[min(2, length(blocks))]
      tagList(
        selectInput(ns("ss_expr_block"), "Expression/transcriptomics block", choices = blocks, selected = guess_e),
        selectInput(ns("ss_meth_block"), "Methylation block", choices = blocks, selected = guess_m)
      )
    })

    output$ss_params_ui <- renderUI({
      d <- mi_dataset(); v <- mi_val()
      if (!isTRUE(d$ok) || is.null(v) || !isTRUE(v$ok)) return(box(width = NULL, title = "Sex-Stratified parameters", status = "primary", solidHeader = FALSE, mi_warn("Select a valid dataset above first.")))
      sex_col <- ss_sex_col()
      cov_choices <- ss_covariate_choices()
      cov_guess <- cov_choices[grepl("drug|treatment|therapy", cov_choices, ignore.case = TRUE)][1]

      box(
        width = NULL, title = "Sex-Stratified parameters", status = "primary", solidHeader = FALSE,
        if (is.null(sex_col)) mi_warn("No Sex/Gender column detected - \"All (pooled)\" still works; Female/Male splitting is unavailable.")
        else mi_ok(sprintf("Sex column detected: \"%s\".", sex_col)),
        hr(),
        h5("Omics blocks"),
        uiOutput(ns("ss_block_role_ui")),
        hr(),
        h5("Engine"),
        radioButtons(ns("ss_engine"), NULL, choices = MSS_ENGINE_CHOICES, selected = "diablo"),
        hr(),
        h5("Sex stratification"),
        radioButtons(ns("ss_sex_mode"), NULL, choices = MSS_SEX_MODE_CHOICES, selected = "pooled"),
        hr(),
        h5("Adjustment covariate"),
        selectInput(ns("ss_covariate"), NULL, choices = c("(none)" = "", stats::setNames(cov_choices, cov_choices)), selected = cov_guess %||% ""),
        p(class = "submodule-desc", "Adjusted for during in-fold feature selection (e.g. drug), matching the pipeline's own design - optional."),
        hr(),
        h5("Parameters (defaults = the pipeline's own constants)"),
        fluidRow(
          column(6, numericInput(ns("ss_top_expr"), "Top expression features", value = MSS_DEFAULTS$top_expr, min = 5, max = 2000, step = 5)),
          column(6, numericInput(ns("ss_top_meth"), "Top methylation features", value = MSS_DEFAULTS$top_meth, min = 5, max = 2000, step = 5))
        ),
        numericInput(ns("ss_ncomp"), "DIABLO components (ncomp)", value = MSS_DEFAULTS$ncomp, min = 1, max = 5, step = 1),
        fluidRow(
          column(6, numericInput(ns("ss_folds"), "CV folds", value = MSS_DEFAULTS$folds, min = 2, max = 10, step = 1)),
          column(6, numericInput(ns("ss_repeats"), "CV repeats", value = MSS_DEFAULTS$repeats, min = 1, max = 20, step = 1))
        ),
        fluidRow(
          column(6, numericInput(ns("ss_keepx_min"), "keepX min", value = MSS_DEFAULTS$keepx_min, min = 2, max = 50, step = 1)),
          column(6, numericInput(ns("ss_keepx_max"), "keepX max", value = MSS_DEFAULTS$keepx_max, min = 2, max = 100, step = 1))
        ),
        conditionalPanel(condition = sprintf("input['%s'] == 'rf'", ns("ss_engine")),
                          numericInput(ns("ss_ntree"), "Random Forest ntree", value = MSS_DEFAULTS$ntree, min = 100, max = 2000, step = 100)),
        hr(),
        actionButton(ns("ss_run_btn"), "Run Sex-Stratified Analysis", icon = icon("play"), class = "btn-primary btn-sm", width = "100%"),
        uiOutput(ns("ss_run_status_ui"))
      )
    })

    ss_params <- reactive(list(
      top_expr = input$ss_top_expr %||% MSS_DEFAULTS$top_expr, top_meth = input$ss_top_meth %||% MSS_DEFAULTS$top_meth,
      top_expr_rf = input$ss_top_expr %||% MSS_DEFAULTS$top_expr_rf, top_meth_rf = input$ss_top_meth %||% MSS_DEFAULTS$top_meth_rf,
      ncomp = input$ss_ncomp %||% MSS_DEFAULTS$ncomp,
      folds = input$ss_folds %||% MSS_DEFAULTS$folds, repeats = input$ss_repeats %||% MSS_DEFAULTS$repeats,
      keepx_min = input$ss_keepx_min %||% MSS_DEFAULTS$keepx_min, keepx_max = input$ss_keepx_max %||% MSS_DEFAULTS$keepx_max,
      ntree = input$ss_ntree %||% MSS_DEFAULTS$ntree,
      min_selected_diablo = MSS_DEFAULTS$min_selected_diablo, min_selected_rf = MSS_DEFAULTS$min_selected_rf,
      min_train_rows_rf = MSS_DEFAULTS$min_train_rows_rf
    ))

    run_ss <- function() {
      d <- req(mi_dataset())
      mss_run_stratified(
        d$layers[[input$ss_expr_block]], d$layers[[input$ss_meth_block]], d$sample_meta, input$outcome_col,
        covariate_col = if (nzchar(input$ss_covariate %||% "")) input$ss_covariate else NULL,
        sex_mode = input$ss_sex_mode %||% "pooled", engine = input$ss_engine %||% "diablo", params = ss_params()
      )
    }

    if (isTRUE(ARTHOMIX_ASYNC_AVAILABLE)) {
      ss_task <- ExtendedTask$new(function(expr, meth, meta, outcome_col, covariate_col, sex_mode, engine, params) {
        promises::future_promise(mss_run_stratified(expr, meth, meta, outcome_col, covariate_col, sex_mode, engine, params), seed = TRUE)
      })
      observeEvent(input$ss_run_btn, {
        d <- req(mi_dataset())
        req(input$outcome_col, input$ss_expr_block, input$ss_meth_block)
        sex_mode <- input$ss_sex_mode %||% "pooled"
        validate(need(identical(sex_mode, "pooled") || !is.null(ss_sex_col()), "No Sex/Gender column found. Switch Sex stratification to \"All (pooled)\", or use a dataset with a Sex/Gender column."))
        expr <- d$layers[[input$ss_expr_block]]; meth <- d$layers[[input$ss_meth_block]]
        meta <- d$sample_meta; outcome_col <- input$outcome_col
        covariate_col <- if (nzchar(input$ss_covariate %||% "")) input$ss_covariate else NULL
        engine <- input$ss_engine %||% "diablo"
        p <- ss_params()
        ss_state$error <- NULL; ss_state$result <- NULL; ss_state$submitted <- TRUE
        ss_state$preselection <- mi_presel()
        session$onFlushed(function() ss_task$invoke(expr, meth, meta, outcome_col, covariate_col, sex_mode, engine, p), once = TRUE)
      })
      observe({
        res <- tryCatch(ss_task$result(), error = function(e) e)
        if (inherits(res, "shiny.silent.error")) return()
        ss_state$submitted <- FALSE
        if (inherits(res, "error")) { ss_state$error <- conditionMessage(res); return() }
        if (!isTRUE(res$ok)) { ss_state$error <- res$error; return() } else { ss_state$result <- res }
      })
      ss_running <- reactive(identical(ss_task$status(), "running") || isTRUE(ss_state$submitted))
    } else {
      observeEvent(input$ss_run_btn, {
        sex_mode <- input$ss_sex_mode %||% "pooled"
        validate(need(identical(sex_mode, "pooled") || !is.null(ss_sex_col()), "No Sex/Gender column found. Switch Sex stratification to \"All (pooled)\", or use a dataset with a Sex/Gender column."))
        showNotification("Running Sex-Stratified analysis synchronously (future/promises not installed) - the app will be briefly unresponsive.", type = "message", duration = 5)
        ss_state$preselection <- mi_presel()
        res <- run_ss()
        ss_state$error <- if (!isTRUE(res$ok)) res$error else NULL
        if (isTRUE(res$ok)) ss_state$result <- res
      })
      ss_running <- reactive(FALSE)
    }

    observe({
      if (isTRUE(ss_running())) {
        shinyjs::disable(ns("ss_run_btn"))
        shinyjs::html(ns("ss_run_btn"), as.character(tagList(icon("spinner", class = "fa-spin"), " Running...")))
      } else {
        shinyjs::enable(ns("ss_run_btn"))
        shinyjs::html(ns("ss_run_btn"), as.character(tagList(icon("play"), " Run Sex-Stratified Analysis")))
      }
    })

    output$ss_run_status_ui <- renderUI({
      if (!isTRUE(input$ss_run_btn > 0)) return(NULL)
      if (isTRUE(ss_running())) return(div(class = "empty-note", icon("spinner", class = "fa-spin"), " Running - nested CV can take a minute or more."))
      if (!is.null(ss_state$error)) return(mi_stop(ss_state$error))
      if (!is.null(ss_state$result)) return(mi_ok("Finished - see the results panel to the right."))
      NULL
    })

    output$ss_results_ui <- renderUI({
      if (!isTRUE(input$ss_run_btn > 0)) return(multi_empty_state("Set parameters and click \"Run Sex-Stratified Analysis\" to see results here."))
      if (isTRUE(ss_running())) return(div(class = "empty-note", icon("spinner", class = "fa-spin"), " Running - the rest of the app stays usable while this runs."))
      if (!is.null(ss_state$error)) return(mi_stop(ss_state$error))
      res <- ss_state$result
      if (is.null(res)) return(multi_empty_state())
      perf <- res$performance
      panels <- res$panels
      skipped <- Filter(function(r) !isTRUE(r$ok), res$strata)
      presel <- ss_state$preselection

      tagList(
        box(width = NULL, title = mi_metric_label("Performance by stratum (nested cross-validated AUROC)", !is.null(presel), "Performance by stratum: AUROC"), status = "primary", solidHeader = FALSE,
            mi_preselection_warning_ui(presel),
            div(style = "display:flex; gap:10px; flex-wrap:wrap; margin-bottom:10px;",
                lapply(seq_len(nrow(perf)), function(i) {
                  call_i <- if ("auroc_call" %in% colnames(perf)) perf$auroc_call[i] else multi_auroc_call(perf$auroc[i], perf$ci_lo[i], perf$ci_hi[i])
                  mark <- switch(call_i, above_chance = " *", below_chance = " †", "")
                  col <- switch(call_i, above_chance = ARTHOMIX_COLORS$aqua, below_chance = ARTHOMIX_COLORS$red, ARTHOMIX_COLORS$blue)
                  mi_stat_card(
                    sprintf("%.3f [%.3f, %.3f]", perf$auroc[i], perf$ci_lo[i], perf$ci_hi[i]),
                    sprintf("%s (n=%d)%s", perf$stratum[i], perf$n[i], mark),
                    col)
                })),
            p(class = "submodule-desc", "* genuinely exceeds chance (95% CI entirely above 0.5). ",
              "† significantly BELOW chance (95% CI entirely below 0.5) - this is NOT a validation success; it typically signals a label/orientation error or overfitting to a spuriously anti-correlated small sample, and should be investigated, not read as evidence of discrimination."),
            DT::dataTableOutput(ns("ss_perf_table")),
            div(class = "table-toolbar", downloadButton(ns("ss_dl_perf"), "Download performance (CSV)", class = "btn-sm"))),
        box(width = NULL, title = if (identical(res$engine, "rf")) "Feature panel (Random Forest importance)" else "Feature panel (DIABLO loadings)", status = "primary", solidHeader = FALSE,
            if (!is.null(res$panel_note)) mi_warn(res$panel_note),
            if (is.null(panels) || nrow(panels) == 0) mi_warn("No panel available.") else tagList(
              DT::dataTableOutput(ns("ss_panel_table")),
              div(class = "table-toolbar", downloadButton(ns("ss_dl_panel"), "Download panel (CSV)", class = "btn-sm"))
            )),
        box(width = NULL, title = "Biomarker comparison by sex", status = "primary", solidHeader = FALSE,
            p(class = "submodule-desc", "One row per candidate feature. A value in the Female/Male/Pooled column means it was selected in that stratum's panel; blank means it wasn't."),
            if (is.null(res$panels_wide) || nrow(res$panels_wide) == 0) mi_warn("Not available - run \"Female and Male separately\" (or compare separate pooled/female/male runs) to populate this comparison.") else tagList(
              DT::dataTableOutput(ns("ss_panel_wide_table")),
              div(class = "table-toolbar", downloadButton(ns("ss_dl_panel_wide"), "Download comparison (CSV)", class = "btn-sm"))
            )),
        if (length(skipped) > 0) box(width = NULL, title = "Strata skipped", status = "primary", solidHeader = FALSE,
            tags$ul(lapply(names(skipped), function(nm) tags$li(sprintf("%s: %s", nm, skipped[[nm]]$error)))))
      )
    })

    output$ss_perf_table <- DT::renderDataTable({
      DT::datatable(req(ss_state$result)$performance, rownames = FALSE, options = list(dom = "t"), class = "stripe hover compact")
    })
    output$ss_dl_perf <- downloadHandler(function() "sex_stratified_performance.csv", function(file) {
      perf <- req(ss_state$result)$performance
      if (!is.null(ss_state$preselection)) perf$preselected_panel <- TRUE
      utils::write.csv(perf, file, row.names = FALSE)
    })
    output$ss_panel_table <- DT::renderDataTable({
      DT::datatable(req(ss_state$result)$panels, rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE), class = "stripe hover compact")
    })
    output$ss_dl_panel <- downloadHandler(function() "sex_stratified_panel.csv", function(file) utils::write.csv(req(ss_state$result)$panels, file, row.names = FALSE))
    output$ss_panel_wide_table <- DT::renderDataTable({
      DT::datatable(req(ss_state$result)$panels_wide, rownames = FALSE, filter = "top", options = list(pageLength = 15, scrollX = TRUE), class = "stripe hover compact")
    })
    output$ss_dl_panel_wide <- downloadHandler(function() "sex_stratified_biomarker_comparison.csv", function(file) utils::write.csv(req(ss_state$result)$panels_wide, file, row.names = FALSE))

    observe({
      if (is.null(multi_results)) return()
      d <- tryCatch(mi_dataset(), error = function(e) NULL)
      if (is.null(d) || !isTRUE(d$ok)) return()
      multi_results$integration <- list(
        cell = list(label = d$label),
        ## B-019: TRUE when the DIABLO / SNF results here were computed on an outcome-selected preloaded panel
        preselected = !is.null(diablo_state$preselection) || !is.null(snf_state$preselection),
        perf = if (!is.null(diablo_state$result)) mi_diablo_performance_summary(diablo_state$result) else NULL,
        snf_perf = if (!is.null(snf_state$result)) snf_state$result$params else NULL,
        ## Hand-off so SNF Clustering can reuse this fused network without rerunning SNF.
        snf = if (!is.null(snf_state$result)) list(
          result = snf_state$result, layers = snf_state$layers_used, sample_meta = snf_state$sample_meta,
          dataset_label = snf_state$dataset_label, run_at = Sys.time(),
          preselected = !is.null(snf_state$preselection), preselection_note = snf_state$preselection$note,
          cell_key = snf_state$preselection$cell_key
        ) else NULL
      )
      multi_results$integration_stratified <- if (!is.null(ss_state$result)) list(cell = list(label = d$label), result = ss_state$result, preselected = !is.null(ss_state$preselection)) else NULL
    })

    ## ---- provenance records (session-wide Analysis records log) ----
    observeEvent(diablo_state$result, {
      r <- diablo_state$result; if (is.null(r) || !isTRUE(r$ok)) return()
      ps <- mi_diablo_performance_summary(r)
      arthomix_provenance_push(arthomix_provenance_record(
        module = "mod_multi_integration_diablo",
        checksum_input = list(ids = rownames(r$fit$X[[1]]), features = lapply(r$fit$X, colnames), classes = r$params$classes),
        params = list(blocks = r$params$blocks, n_samples = r$params$n_samples, outcome = input$outcome_col, ncomp = r$params$ncomp, ncomp_mode = r$params$ncomp_mode,
                      keepX = r$params$keepX, keepx_mode = r$params$keepx_mode, design = r$params$design_mode, distance = r$params$distance,
                      validation = r$params$validation_method, folds = r$params$folds, nrepeat = r$params$nrepeat, nested = isTRUE(r$nested),
                      ber = ps$ber, oof_auroc = if (!is.null(ps$auc)) ps$auc$AUC[1] else NA_real_),
        seed = r$params$seed, packages = c("mixOmics", "pROC", "caret"),
        extra = list(dataset = tryCatch(mi_dataset()$label, error = function(e) NA_character_))
      ), session = session, dedupe = TRUE)
    })
    observeEvent(snf_state$result, {
      r <- snf_state$result; if (is.null(r) || !isTRUE(r$ok)) return()
      arthomix_provenance_push(arthomix_provenance_record(
        module = "mod_multi_integration_snf",
        checksum_input = list(ids = names(r$clusters), blocks = r$params$blocks, W = round(r$W, 6)),
        params = r$params[c("blocks", "n_samples", "k", "alpha", "t", "k_mode", "alpha_mode", "t_mode", "n_clusters", "cluster_mode", "cluster_method", "standardize")],
        seed = r$params$seed, packages = c("SNFtool"),
        extra = list(dataset = tryCatch(mi_dataset()$label, error = function(e) NA_character_), cluster_sizes = as.list(table(r$clusters)))
      ), session = session, dedupe = TRUE)
    })
    observeEvent(ss_state$result, {
      r <- ss_state$result; if (is.null(r) || !isTRUE(r$ok)) return()
      arthomix_provenance_push(arthomix_provenance_record(
        module = "mod_multi_integration_sexstratified",
        checksum_input = list(perf = r$performance %||% r$per_stratum %||% names(r)),
        params = list(engine = input$ss_engine, sex_mode = input$ss_sex_mode, covariate = input$ss_covariate, top_expr = input$ss_top_expr, top_meth = input$ss_top_meth,
                      ncomp = input$ss_ncomp, folds = input$ss_folds, repeats = input$ss_repeats),
        seed = NULL, packages = c("mixOmics", "randomForest", "limma", "pROC"),
        extra = list(dataset = tryCatch(mi_dataset()$label, error = function(e) NA_character_))
      ), session = session, dedupe = TRUE)
    })
  })
}
