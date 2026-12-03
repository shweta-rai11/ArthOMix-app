## 00_setup.R - shared by cs1/cs2/cs3. Run with the working directory = ArthOMix app root.
## Loads the app's own code exactly as Shiny would (global.R, then every top-level R/*.R file,
## which includes R/0_load_omics_modules.R and R/0b_load_shared_modules.R), without starting the app.
stopifnot(file.exists("global.R"), file.exists("data_paths.R"))

OUT_DIR <- Sys.getenv(
  "CS_OUT_DIR",
  "reproduce/case_studies/output"
)
## Created on first use: the folder is git-ignored, so it does not exist in a fresh clone.
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(OUT_DIR))

## One background worker is enough: nothing in these case studies uses the async path.
if (!nzchar(Sys.getenv("ARTHOMIX_ASYNC_WORKERS", ""))) Sys.setenv(ARTHOMIX_ASYNC_WORKERS = "1")

suppressWarnings(suppressMessages(source("global.R")))
for (.f in sort(list.files("R", pattern = "\\.[rR]$", full.names = TRUE))) {
  suppressWarnings(suppressMessages(source(.f)))
}
rm(.f)

## Same shape as a Shiny fileInput value (name / size / type / datapath).
cs_mkfile <- function(path, type = "text/csv") {
  stopifnot(file.exists(path))
  data.frame(name = basename(path), size = file.info(path)$size, type = type,
             datapath = normalizePath(path), stringsAsFactors = FALSE)
}

cs_out <- function(...) file.path(OUT_DIR, ...)

cs_header <- function(title) {
  cat("\n", strrep("=", 78), "\n", title, "\n", strrep("=", 78), "\n", sep = "")
}

cs_git_state <- function() {
  cat("git HEAD: ", system("git rev-parse HEAD", intern = TRUE), "\n", sep = "")
  cat("git branch: ", system("git rev-parse --abbrev-ref HEAD", intern = TRUE), "\n", sep = "")
  st <- system("git status --short -- R global.R data_paths.R", intern = TRUE)
  cat("uncommitted changes under R/, global.R, data_paths.R:\n")
  if (length(st)) cat(paste0("  ", st), sep = "\n") else cat("  (none)\n")
}

cs_versions <- function(pkgs) {
  cat(R.version.string, "\n")
  cat("Platform: ", R.version$platform, "\n", sep = "")
  for (p in pkgs) cat(sprintf("  %-45s %s\n", p, as.character(utils::packageVersion(p))))
}
