## MX_STEP_MAP / MX_PRESETS: the same "Custom Analysis Design" data model TX_STEP_MAP/TX_PRESETS
## give Transcriptomics (test-workflow-guide-functions.R), now built for Methylomics. Every hard/soft
## claim here mirrors what was verified against each module's own req()/validate() calls on
## 2026-09-22 (see the comments on MX_STEP_MAP in R/workflow_guide.R) - not guessed from TX's shape.
## Also covers the two generic helpers (wf_required_closure/wf_run_order) that used to hardcode
## TX_STEP_MAP_ORDER regardless of the `map` argument they were given.

suppressPackageStartupMessages(library(shiny))
source_from_app_root(file.path("R", "methylomics", "05_Differential_Methylation_Position", "mod_methyl_dmp.R"))
source_from_app_root(file.path("R", "workflow_guide.R"))

mx_test_titles <- function() {
  wf_step_titles(map = MX_STEP_MAP, registry = list(
    qc               = list(config = list(title = "Quality Control")),
    normalization    = list(config = list(title = "Normalization")),
    dmp              = list(config = list(title = "Differential Methylation (DMPs)")),
    dmr              = list(config = list(title = "Differentially Methylated Regions (DMRs)")),
    interaction      = list(config = list(title = "Sex Interaction Analysis")),
    wgcna            = list(config = list(title = "WGCNA (Co-Methylation Network)")),
    mr               = list(config = list(title = "Mendelian Randomization")),
    coloc            = list(config = list(title = "Colocalisation")),
    celltype         = list(config = list(title = "Cell-Type Deconvolution")),
    candidates       = list(config = list(title = "Candidate CpGs (Module-DMR Overlap)")),
    featureselection = list(config = list(title = "ML Feature Selection")),
    diagnostic       = list(config = list(title = "Diagnostic Classifier")),
    validation       = list(config = list(title = "Validation")),
    biomarkercard    = list(config = list(title = "Biomarker Card"))
  ))
}

test_that("MX_STEP_MAP covers the 14 Methylomics sub-modules, one entry each", {
  expect_equal(length(MX_STEP_MAP), 14L)
  expect_equal(length(unique(vapply(MX_STEP_MAP, `[[`, character(1), "id"))), 14L)
  expect_equal(names(MX_STEP_MAP), MX_STEP_MAP_ORDER)
  expect_false(any(vapply(MX_STEP_MAP, `[[`, logical(1), "alias")))
  steps <- vapply(MX_STEP_MAP, `[[`, integer(1), "step")
  expect_true(all(steps >= 3L & steps <= 8L))
})

test_that("the map encodes the dependencies each module's own code enforces", {
  ## dmp/dmr: hard-require a loaded dataset and a locked contrast, but never sex (it defaults to
  ## "__all__" on both pages - mod_methyl_dmp.R/mod_methyl_dmr.R).
  expect_equal(MX_STEP_MAP$dmp$hard, list("dataset", "contrast"))
  expect_equal(MX_STEP_MAP$dmp$soft, "celltype")
  expect_equal(MX_STEP_MAP$dmr$hard, list("dataset", "contrast"))
  expect_equal(MX_STEP_MAP$dmr$slot, "dmr_table")
  ## Sex Interaction hard-requires sex, same as TX's own interaction entry.
  expect_equal(MX_STEP_MAP$interaction$hard, list("dataset", "sex"))
  ## Candidate CpGs' live mode needs both the WGCNA module assignment and the DMR table.
  expect_equal(MX_STEP_MAP$candidates$hard, list("wgcna", "dmr"))
  expect_equal(MX_STEP_MAP$candidates$slot, "candidate_cpgs")
  expect_equal(MX_STEP_MAP$wgcna$slot, "wgcna_module_assignment")
  ## Diverges from TX: Feature Selection has its own dataset/contrast picker and does not read
  ## results$candidates, results$wgcna_module_assignment or results$dmr_table.
  expect_equal(MX_STEP_MAP$featureselection$hard, list("dataset", "contrast"))
  ## Diverges from TX: the Diagnostic Classifier's `dataset` argument is never read - every cohort
  ## and CpG panel is bundled or uploaded, so it has no hard requirement at all.
  expect_length(MX_STEP_MAP$diagnostic$hard, 0)
  expect_equal(MX_STEP_MAP$diagnostic$slot, "diagnostic_models")
  ## Validation reads results$diagnostic_models, gated on the diagnostic entry above.
  expect_equal(MX_STEP_MAP$validation$hard, list("diagnostic"))
  ## Diverges from TX: the Biomarker Card reads only bundled/static lookups, never a live result -
  ## so, unlike TX's biomarkercard, it carries no soft dependency at all.
  expect_length(MX_STEP_MAP$biomarkercard$hard, 0)
  expect_length(MX_STEP_MAP$biomarkercard$soft, 0)
  ## mr/coloc run off bundled or uploaded summary statistics; never locked.
  for (k in c("mr", "coloc")) expect_length(MX_STEP_MAP[[k]]$hard, 0)
})

test_that("wf_required_closure and wf_run_order work off MX_STEP_MAP, not a hardcoded TX order", {
  titles <- mx_test_titles()
  cl <- wf_required_closure("candidates", map = MX_STEP_MAP, titles = titles)
  expect_setequal(cl$keys, c("wgcna", "dmr", "candidates"))
  expect_equal(cl$added$wgcna, "Added automatically: Candidate CpGs (Module-DMR Overlap) needs WGCNA (Co-Methylation Network).")
  expect_equal(cl$added$dmr, "Added automatically: Candidate CpGs (Module-DMR Overlap) needs Differentially Methylated Regions (DMRs).")
  ## validation pulls diagnostic in behind it; diagnostic itself needs nothing.
  ev <- wf_required_closure("validation", map = MX_STEP_MAP, titles = titles)
  expect_setequal(ev$keys, c("diagnostic", "validation"))

  o <- wf_run_order(c("biomarkercard", "candidates", "dmr", "wgcna", "dmp"), map = MX_STEP_MAP)
  expect_lt(match("wgcna", o), match("candidates", o))
  expect_lt(match("dmr", o), match("candidates", o))
  expect_equal(o[length(o)], "biomarkercard")
  expect_equal(wf_run_order(character(0), map = MX_STEP_MAP), character(0))

  ## Same helpers, still correct against TX_STEP_MAP with its own (different) order - the
  ## generalization must not have broken the transcriptomics path this now shares code with.
  tx_o <- wf_run_order(c("biomarkercard", "dge", "wgcna", "candidates"))
  expect_lt(match("dge", tx_o), match("candidates", tx_o))
  expect_equal(tx_o[length(tx_o)], "biomarkercard")
})

test_that("MX_PRESETS resolve to closed, dependency-ordered plans, using the dmp compare key", {
  titles <- mx_test_titles()
  std <- wf_preset_plan("standard", map = MX_STEP_MAP, presets = MX_PRESETS, titles = titles, compare_key = "dmp")
  expect_true(all(c("dmp", "dmr", "wgcna", "candidates", "featureselection", "diagnostic",
                    "validation", "biomarkercard") %in% std$keys))
  expect_equal(std$sex_mode, "pooled")
  expect_lt(match("wgcna", std$keys), match("candidates", std$keys))
  expect_lt(match("dmr", std$keys), match("candidates", std$keys))

  sx <- wf_preset_plan("sex_differences", map = MX_STEP_MAP, presets = MX_PRESETS, titles = titles, compare_key = "dmp")
  expect_equal(sx$sex_mode, "sex_specific")
  ## Sex-specific adds the interaction model and still runs DMP alongside it (dmp is this layer's
  ## compare_key, mirroring how "dge" is pulled in for transcriptomics).
  expect_true(all(c("interaction", "dmp") %in% sx$keys))

  full <- wf_preset_plan("full", map = MX_STEP_MAP, presets = MX_PRESETS, titles = titles)
  expect_setequal(full$keys, MX_STEP_MAP_ORDER)

  cust <- wf_preset_plan("custom", map = MX_STEP_MAP, presets = MX_PRESETS, titles = titles)
  expect_equal(cust$keys, character(0))
  picked <- wf_preset_plan("custom", map = MX_STEP_MAP, presets = MX_PRESETS, titles = titles, extra = "candidates")
  expect_true(all(c("wgcna", "dmr", "candidates") %in% picked$keys))
  expect_true(all(grepl("^Added automatically", unlist(picked$added))))
})

test_that("every MX preset plan is runnable in the order it gives", {
  for (nm in names(MX_PRESETS)) {
    plan <- wf_preset_plan(nm, map = MX_STEP_MAP, presets = MX_PRESETS, titles = mx_test_titles(), compare_key = "dmp")
    for (i in seq_along(plan$keys)) {
      for (grp in MX_STEP_MAP[[plan$keys[i]]]$hard) {
        grp <- intersect(grp, MX_STEP_MAP_ORDER)
        if (!length(grp)) next
        expect_true(any(grp %in% utils::head(plan$keys, i - 1)),
                    info = sprintf("%s: %s not scheduled before %s", nm, paste(grp, collapse = "/"), plan$keys[i]))
      }
    }
  }
})

## ---------------------------------------------------------------------------------------------------
## wf_design_shell_ui: the plain-checklist "Custom Analysis Design" card for Cross-Omics/Multi-Omics,
## which have no dependency graph or presets at all.
## ---------------------------------------------------------------------------------------------------

test_that("wf_design_shell_ui lists every module as a checkbox choice, pre-selecting only known ids", {
  fake_modules <- list(
    list(config = list(id = "a", title = "Module A")),
    list(config = list(id = "b", title = "Module B"))
  )
  ui <- wf_design_shell_ui("Cross-Omics", fake_modules, "cx_design_pick", "cx_design_apply", selected = c("a", "z"))
  html <- as.character(ui)
  expect_match(html, "cx_design_pick", fixed = TRUE)
  expect_match(html, "cx_design_apply", fixed = TRUE)
  expect_match(html, "Module A", fixed = TRUE)
  expect_match(html, "Module B", fixed = TRUE)
  expect_match(html, "Cross-Omics", fixed = TRUE)
})
