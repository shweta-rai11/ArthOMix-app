## End-to-end: the "Start an analysis" guide drives the existing Transcriptomics pages in a real browser.
## It must use the pages' own inputs and run button, so the stored DE result matches a manual run.

skip_if_not_installed("shinytest2")
skip_if_not_installed("chromote")

wf_bar_text <- function(app) gsub("\\s+", " ", tryCatch(app$get_text("#wf_bar"), error = function(e) ""))
wf_wait_bar <- function(app, pattern, timeout = 300) {
  deadline <- Sys.time() + timeout
  repeat {
    txt <- wf_bar_text(app)
    if (grepl(pattern, txt, fixed = TRUE) || Sys.time() >= deadline) return(txt)
    Sys.sleep(1)
  }
}

test_that("the guide walks Transcriptomics to a locked design using the existing pages", {
  app <- new_app_driver(name = "workflow-guide", height = 1000, width = 1400,
                        timeout = 120 * 1000, load_timeout = 600 * 1000)
  on.exit(app$stop(), add = TRUE)
  try(app$wait_for_idle(timeout = 60 * 1000), silent = TRUE)

  home <- app$get_html(".home-hero")
  expect_match(home, "Start an analysis", fixed = TRUE)
  expect_match(home, "Explore Modules", fixed = TRUE)
  expect_equal(lengths(regmatches(home, gregexpr("home-hero-flow-step", home))), 8L)

  app$click("home_start_analysis")
  Sys.sleep(2)
  ## wait_ = FALSE: picking a radio in the dialog updates no output, so the default wait would just time out.
  app$set_inputs(wf_layer = "transcriptomics", wait_ = FALSE)
  app$click("wf_start_confirm")

  ## Step 1 - Choose data: the guide opens on the real Dataset tab. The example cohort is already
  ## loaded at session start, so the guide does not reload it; Continue confirms it.
  txt <- wf_wait_bar(app, "Step 1 of 8")
  expect_match(txt, "Step 1 of 8: Choose data", fixed = TRUE)
  expect_equal(app$get_value(input = "tx_menu"), "Dataset")
  app$click("wf_next")

  ## Step 2 - Choose analysis: preset picker, the comparison (defaulted from the dataset's own
  ## group column, via effective_contrast()'s fallback - it must not wait on the Differential
  ## Expression page's own inputs to mount before showing something) and the sex design, together.
  txt <- wf_wait_bar(app, "Step 2 of 8")
  expect_match(txt, "Step 2 of 8: Choose analysis", fixed = TRUE)
  expect_match(txt, "Transcriptomics analysis design", fixed = TRUE)
  expect_equal(app$get_value(input = "tx_menu"), "Custom Analysis Design")
  txt <- wf_wait_bar(app, "Contrast column: ")
  expect_match(txt, "Contrast column: group", fixed = TRUE)
  expect_false(grepl("Waiting for the page's comparison controls", txt, fixed = TRUE))

  ## Until the design is locked the sidebar is a plain "On this page" list, not the step tracker.
  expect_equal(app$get_js("$('.omics-sidebar[data-server-nav]:visible .sidebar-step-name').map(function(){return $(this).text()}).get().join('|')"),
               "On this page")

  app$set_inputs(wf_sex_mode = "pooled", wait_ = FALSE)
  Sys.sleep(1)
  app$click("wf_next")

  ## Step 3 - Check samples: the cohort composition, shown as the final review before the design
  ## just chosen takes effect; its button is Lock this design.
  txt <- wf_wait_bar(app, "Step 3 of 8")
  expect_match(txt, "Step 3 of 8: Check samples", fixed = TRUE)
  expect_match(txt, "Groups (group):", fixed = TRUE)
  expect_match(txt, "Lock this design", fixed = TRUE)

  app$click("wf_next")
  ## Locking the design hands the rest of the pipeline to the sidebar-driven navigation: the guide
  ## box empties, Overview and Datasets (the Check samples page) opens, the comparison is applied to
  ## the Differential Expression page, and the sidebar becomes the step tracker for the chosen design.
  for (i in 1:240) {
    if (identical(app$get_value(input = "tx_menu"), "Overview and Datasets")) break
    Sys.sleep(0.5)
  }
  expect_equal(app$get_value(input = "tx_menu"), "Overview and Datasets")
  ## The design's comparison must be what the Differential Expression page shows when the user
  ## opens it. Its inputs only exist once that page is on screen (Shiny suspends hidden outputs),
  ## so open it from the sidebar, as a user would, before reading them.
  ## Locking is still re-arranging the tabs when this runs, so a single request can be overtaken;
  ## ask again until the page is actually open.
  for (i in 1:240) {
    on_dge <- identical(app$get_value(input = "tx_menu"), "Differential Expression")
    if (on_dge && identical(app$get_value(input = "tx_dge-contrast_col"), "group")) break
    if (!on_dge && i %% 6 == 1) app$run_js("Shiny.setInputValue('tx_nav_go','dge',{priority:'event'})")
    Sys.sleep(0.5)
  }
  expect_equal(app$get_value(input = "tx_menu"), "Differential Expression")
  expect_equal(app$get_value(input = "tx_dge-contrast_col"), "group")
  expect_false(grepl("Start an analysis", wf_bar_text(app), fixed = TRUE))
  for (i in 1:240) {
    if (isTRUE(app$get_js("$('.omics-sidebar[data-server-nav]:visible .sidebar-step-header').length") >= 7)) break
    Sys.sleep(0.5)
  }
  expect_equal(
    app$get_js("$('.omics-sidebar[data-server-nav]:visible .sidebar-step-name').map(function(){return $(this).text()}).get().join('|')"),
    paste(c("Choose data", "Check samples", "Run analysis", "Explore biomarkers",
            "Biomarker modeling", "Validate", "Interpret biomarkers"), collapse = "|"))
})

test_that("the Transcriptomics page is one step-driven navigation, and tabs follow the pipeline", {
  app <- new_app_driver(name = "workflow-shell", height = 1000, width = 1400,
                        timeout = 120 * 1000, load_timeout = 600 * 1000)
  on.exit(app$stop(), add = TRUE)
  try(app$wait_for_idle(timeout = 60 * 1000), silent = TRUE)
  app$set_inputs(sidebar_tabs = "transcriptomics", wait_ = FALSE)

  ## Before an analysis is set up the sidebar is a plain "On this page" list (the step tracker
  ## appears once a design is locked - covered by the test above).
  for (i in 1:240) {
    if (isTRUE(app$get_js("$('.omics-sidebar[data-server-nav]:visible .sidebar-step-header').length") >= 1)) break
    Sys.sleep(0.5)
  }
  expect_equal(app$get_js("$('.omics-sidebar[data-server-nav]:visible .sidebar-step-name').map(function(){return $(this).text()}).get().join('|')"),
               "On this page")

  ## One navigation per level: the horizontal strip is hidden and the guide bar's own dot strip is gone.
  expect_true(app$get_js("$('#tx_menu').hasClass('nav-hidden') && $('#tx_menu').is(':hidden')"))
  expect_equal(app$get_js("$('.wf-bar-steps:visible').length"), 0L)

  ## Breadcrumb in place of the bare page title. It is a uiOutput, so wait for it to render.
  for (i in 1:240) {
    if (isTRUE(nzchar(app$get_js("$('.page-breadcrumb:visible').text()")))) break
    Sys.sleep(0.5)
  }
  expect_equal(app$get_js("$('.page-header-crumbed h2').length"), 0L)
  expect_match(app$get_js("$('.page-breadcrumb:visible').text().replace(/\\s+/g,' ').trim()"),
               "Home", fixed = TRUE)

  ## Added in reverse pipeline order, the tabs still come out in pipeline order.
  tab_values <- function() app$get_js("$('#tx_menu li a').map(function(){return $(this).data('value')}).get().join(' > ')")
  added <- c(candidates = "Candidate Gene Identification", wgcna = "WGCNA Co-expression Network", dge = "Differential Expression")
  for (m in names(added)) {
    app$click(paste0("sm_toggle_", m))
    ## Each tab is inserted by the server; wait for it rather than sleeping a fixed time.
    for (i in 1:240) {
      if (grepl(added[[m]], tab_values(), fixed = TRUE)) break
      Sys.sleep(0.5)
    }
  }
  expect_equal(app$get_js("$('#tx_menu li a').map(function(){return $(this).data('value')}).get().join(' > ')"),
               paste("Dataset > Custom Analysis Design > Differential Expression",
                     "WGCNA Co-expression Network > Candidate Gene Identification > Sub-modules", sep = " > "))

  ## Candidates is locked until WGCNA has run, and says so - but its tab still opens.
  sidebar_row <- function(key) app$get_js(sprintf(
    "(function(){var a=$('.omics-sidebar[data-server-nav] a[onclick*=\"%s\\'\"]');return a.length? a.text().replace(/\\s+/g,' ').trim()+'|'+a.attr('class') : 'ABSENT';})()", key))
  expect_match(sidebar_row("candidates"), "sm-state-locked", fixed = TRUE)
  expect_match(app$get_js("$('#smreason_candidates').text()"), "WGCNA", fixed = TRUE)
  app$run_js("Shiny.setInputValue('tx_nav_go','candidates',{priority:'event'})"); Sys.sleep(2)
  expect_equal(app$get_value(input = "tx_menu"), "Candidate Gene Identification")

  ## Diagnostic Model is one tab with two sidebar rows; the step 7 row opens its External Validation tab.
  app$click("sm_toggle_diagnostic"); Sys.sleep(4)
  expect_match(sidebar_row("diagnostic"), "Diagnostic Model", fixed = TRUE)
  expect_match(sidebar_row("diagnostic_external"), "External Validation", fixed = TRUE)
  app$run_js("Shiny.setInputValue('tx_nav_go','diagnostic_external',{priority:'event'})"); Sys.sleep(5)
  expect_equal(app$get_value(input = "tx_menu"), "Diagnostic Model")
  expect_equal(app$get_value(input = "tx_diagnostic-main_tabs"), "External Validation")
  expect_match(sidebar_row("diagnostic_external"), "active", fixed = TRUE)
  expect_false(grepl("active", sidebar_row("diagnostic"), fixed = TRUE))

  ## Every other jump route still lands, and the breadcrumb follows.
  app$run_js("Shiny.setInputValue('header_search_submit','Immune Deconvolution',{priority:'event'})"); Sys.sleep(3)
  expect_equal(app$get_value(input = "tx_menu"), "Sub-modules")
  expect_match(app$get_js("$('.page-breadcrumb:visible').text()"), "Add analyses", fixed = TRUE)
  app$run_js("Shiny.setInputValue('tx_crumb_home', Math.random(), {priority:'event'})"); Sys.sleep(2)
  expect_equal(app$get_value(input = "sidebar_tabs"), "home")
})
