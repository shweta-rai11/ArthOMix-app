# Case studies driven through the interface (shinytest2)

These scripts repeat the thesis case studies by operating the real ArthOMix interface in a headless browser,
rather than by calling the module functions directly. They were first used on 8 October 2026, which gives the
folder its name. They still run with the current release.

## Running

From the application folder (the folder that contains `global.R`):

```sh
LANG=en_US.UTF-8 NOT_CRAN=true Rscript reproduce/case_studies/gui_20261008/<script>
```

Output is written to `reproduce/case_studies/output/gui/`. Set the `CS_GUI_OUT` environment variable to write it
elsewhere.

## Contents

| File or folder | Purpose |
|---|---|
| `cs23d.R` | Case study 1 (unadjusted and sex-adjusted differential expression), case study 2 (upload, DMP tab, SVA tab) and case study 3 (Cross-Omics on the live session results, four configurations) |
| `cs1sens.R` | Case study 1 variants: no annotation file, data declared as already log-transformed, raw counts refused |
| `cs4b.R` | Case study 4: Dataset Workspace, Biomarker Discovery (DIABLO) and SNF Clustering |
| `cs4snf.R` | Case study 4: SNF Clustering, including the Clinical tab (group, sex) |
| `figs123.R` | Screenshots of case studies 1 to 3 |
| `helpers.R` | Shared helper functions for the scripts above |
| `panel_text/` | Text of the result panels from the 8 October 2026 runs. Case studies 2 to 4 have changed since; see [`../README.md`](../README.md) |
| `figures/` | Screenshots from the 8 October 2026 runs |

## Notes for running shinytest2 against ArthOMix

- `set_inputs()` on a tab or select input that does not trigger an output update needs `wait_ = FALSE`.
- Dismiss the Methylomics "Data loaded" dialog before taking screenshots.
- The headless browser needs a UTF-8 locale; otherwise Greek letters appear as byte codes.
- In Biomarker Discovery, the outcome selector starts on the first metadata column (`sample`); set it to `group`.
- Case study 4 values depend on the platform; see [`../README.md`](../README.md).
