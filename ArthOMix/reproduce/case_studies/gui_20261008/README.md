# Case studies run through the ArthOMix interface (8 October 2026)

shinytest2 drivers that reproduce the four case studies of the thesis Results section in the
real Shiny interface (not via the module functions). Run from the app root with
`LANG=en_US.UTF-8 NOT_CRAN=true Rscript reproduce/case_studies/gui_20261008/<script>`. Outputs go to
`reproduce/case_studies/output/gui/` (override with the `CS_GUI_OUT` environment variable).

- cs23d.R    case studies 1 (naive + sex-adjusted DE), 2 (upload, DMP tab, SVA tab) and 3 (live-results integration, 4 configurations)
- cs1sens.R  case study 1 sensitivity variants (no annotation file; declared log-transformed; raw-count refusal)
- cs4b.R     case study 4 workspace -> Biomarker Discovery (DIABLO) -> SNF Clustering
- cs4snf.R   case study 4 SNF Clustering incl. Clinical tab (group, sex)
- figs123.R  figure captures for case studies 1-3
- panel_text/  text of the result panels as captured from the interface
- figures/     the screenshots used as Figures 5.12-5.15 of the thesis chapter

Known gotchas: shinytest2 set_inputs() on tabset/select inputs that trigger no output update needs
`wait_ = FALSE`; the Methylomics "Data loaded" modal must be dismissed before screenshots; the
headless browser needs a UTF-8 locale or Greek letters render as byte codes; the Biomarker Discovery
outcome selector defaults to the first metadata column ("sample"), not "group".
