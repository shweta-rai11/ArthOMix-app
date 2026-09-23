## R/dataset_import_audit.R
## GEO-import audit: an "is this series analysis-ready?" summary card shown between "Fetch" and
## "Load this dataset" on a Dataset tab's GEO panel. Before this, a Fetch only reported a sample
## count and a data-type note - organism, technology, field detection and duplicates were never
## surfaced until after (or never at all). This makes that inspection happen before commit, not
## only discoverable after loading (reviewer request, 2026-09-22, re: GSE117769).
##
## Deliberately a plain helper (not a moduleServer submodule, unlike dataset_cohort_summary.R):
## it has no input state of its own, just formats whatever the calling module's own GEO-fetch
## reactives already computed, the same way duplicate_feature_note() does in mod_dataset.R.

## First metadata column whose name matches any of `patterns` (case-insensitive); GEO series
## matrices conventionally carry organism as "organism_ch1".
ia_find_col <- function(meta, patterns) {
  cols <- colnames(meta)
  for (p in patterns) {
    hit <- cols[grepl(p, cols, ignore.case = TRUE)]
    if (length(hit)) return(hit[1])
  }
  NULL
}

ia_organism <- function(meta) {
  col <- ia_find_col(meta, c("^organism_ch1$", "organism"))
  if (is.null(col)) return(NA_character_)
  vals <- unique(stats::na.omit(as.character(meta[[col]])))
  vals <- vals[nzchar(vals)]
  if (!length(vals)) NA_character_ else paste(vals, collapse = ", ")
}

ia_col_vals <- function(meta, col) {
  if (is.null(col) || identical(col, "(none)") || !col %in% colnames(meta)) return(NULL)
  as.character(meta[[col]])
}

## Builds the audit's rows + analysis-ready verdict for a fetched-but-not-yet-loaded GEO series.
## `expr`/`meta` are the fetched expression/beta matrix and its full sample metadata; `group_col`/
## `sex_col` are the currently mapped columns (NULL/"(none)" if unmapped); `group_detected`/
## `sex_detected` say whether that mapping was a confident guess_col() match (vs a bare fallback) -
## this is what "field detected" reports, independent of whatever the user later overrides it to.
build_import_audit <- function(acc, technology_label, expr_type_label, expr, meta,
                                group_col, group_detected, sex_col, sex_detected,
                                min_samples = 4L) {
  n_samples <- ncol(expr)
  organism <- ia_organism(meta)

  group_vals <- ia_col_vals(meta, group_col)
  group_counts <- if (!is.null(group_vals)) sort(table(group_vals), decreasing = TRUE) else NULL

  sex_vals <- ia_col_vals(meta, sex_col)
  sex_norm <- if (!is.null(sex_vals)) {
    ifelse(grepl("^f(emale)?$", sex_vals, ignore.case = TRUE), "Female",
    ifelse(grepl("^m(ale)?$", sex_vals, ignore.case = TRUE), "Male", "Other/unspecified"))
  } else NULL
  n_female <- if (!is.null(sex_norm)) sum(sex_norm == "Female") else 0L
  n_male   <- if (!is.null(sex_norm)) sum(sex_norm == "Male") else 0L
  n_missing_sex <- n_samples - n_female - n_male

  dup_samples  <- sum(duplicated(rownames(meta)))
  dup_features <- sum(duplicated(rownames(expr)))
  duplicates_found <- (dup_samples + dup_features) > 0

  common <- intersect(colnames(expr), rownames(meta))
  reasons <- character(0)
  if (length(common) < min_samples) {
    reasons <- c(reasons, sprintf(
      "Fewer than %d sample IDs match between the fetched matrix and metadata (%d matched) - \"Load this dataset\" will refuse to load until this is fixed.",
      min_samples, length(common)))
  }
  if (!isTRUE(group_detected)) {
    reasons <- c(reasons, "Disease/group field could not be confidently detected from the metadata's column names - double-check the mapping above before loading.")
  }
  if (!isTRUE(sex_detected)) {
    reasons <- c(reasons, "No sex field detected - sex-stratified analysis strategies won't be available for this dataset unless mapped manually above.")
  }
  if (duplicates_found) {
    reasons <- c(reasons, sprintf("%d duplicate sample ID(s) and %d duplicate feature ID(s) detected in the fetched data.", dup_samples, dup_features))
  }

  blocked <- length(common) < min_samples
  status <- if (blocked) "blocked" else if (length(reasons) > 0) "warning" else "ready"

  rows <- list(
    c("GEO accession", acc),
    c("Organism", if (is.na(organism)) "Not reported" else organism),
    c("Technology", technology_label),
    c("Samples retrieved", as.character(n_samples)),
    c("Expression type", expr_type_label),
    c("Disease/group field detected", if (isTRUE(group_detected)) "Yes" else "No"),
    c("Sex field detected", if (isTRUE(sex_detected)) "Yes" else "No"),
    c("Female", as.character(n_female)),
    c("Male", as.character(n_male)),
    c("Missing sex", as.character(n_missing_sex)),
    c("Duplicates", if (duplicates_found) "Detected" else "Not detected"),
    c("Analysis-ready", if (status == "ready") "Yes" else "Warning")
  )

  list(rows = rows, group_counts = group_counts, status = status, reasons = reasons)
}

## Renders the audit as a `.card`, styled like the app's other Dataset-tab summary cards
## (dataset_cohort_summary.R's "Cohort composition", mod_methyl_coloc.R's validation summary).
import_audit_box <- function(audit) {
  if (is.null(audit)) return(NULL)
  status_note_class <- if (audit$status == "ready") "wf-note-ok" else "wf-note-error"
  div(
    class = "card",
    div(class = "card-title", icon("clipboard-check"), "Import audit"),
    p(class = "card-subtitle", "What was found in this series, before it becomes the active dataset."),
    tags$table(class = "table table-sm", tags$tbody(
      lapply(audit$rows, function(r) tags$tr(tags$td(r[1]), tags$td(strong(r[2]))))
    )),
    if (!is.null(audit$group_counts) && length(audit$group_counts) > 0) {
      div(style = "margin: 6px 0 10px 0; font-size: 13px;",
          strong("Group breakdown: "),
          paste(sprintf("%s (n=%d)", names(audit$group_counts), as.integer(audit$group_counts)), collapse = ", "))
    },
    if (length(audit$reasons) > 0) {
      tagList(lapply(audit$reasons, function(r) div(class = paste("empty-note", status_note_class), icon("triangle-exclamation"), " ", r)))
    } else {
      div(class = "empty-note wf-note-ok", icon("circle-check"), " This series looks analysis-ready.")
    }
  )
}
