# Where every bundled file in `data/preloaded/` comes from

The precomputed results in the app are the results reported in the thesis
(`sweta_rai_revision.docx`, 1 December 2026). `provenance.csv` lists every file under
`data/preloaded/` with its source, the source path, the script that wrote it (for files from the
analysis repositories) and its SHA-256. `tests/testthat/test-app-thesis-consistency.R` checks that
the bundled files give the numbers quoted in Chapters 2-4.

Re-check the sources at any time:

```
python3 reproduce/provenance/verify_provenance.py --repos <folder with the repo clones> \
        --dropbox ~/Library/CloudStorage/Dropbox
```

## Summary (140 files, every one checked)

| Status | Files | Source |
|---|---|---|
| Byte-identical to a git-tracked output | 56 | MULTIOMICS e3f7223, Research_Q2_TRANSCRIPTOMICS_sexstratified 51aecc7, TRANSCRIPTOMICS 782b258, METHYLOMICS 8364c0c (QC tables) |
| Byte-identical to a file in Dropbox | 67 | `THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q2/Q3…_COPY` and `COMBINED/INTEGRATED_OMICS` |
| Derived from a thesis file or a public download | 17 | listed below |
| Not verified | 0 | |

Byte-identical means the SHA-256 of the bundled file equals the source file's (for Git LFS files,
the LFS object id). Nothing was regenerated.

## Thesis versions used (updated 2026-12-05)

- **Chapter 3 (methylomics)** comes from `Research_Q3_METHYLOMICS_sexstratified_COPY` (the run the
  thesis reports): SVA DMPs (7 female, 0 male, 17 combined at FDR < 0.05), dmrff DMRs (3 female,
  6 male, 7 combined), WGCNA (10 female and 7 male modules), the MR screen (14 female, 15 male
  CpGs), colocalisation (3 supported, 18 refuted of 27), and the stage-10 diagnostic models for all
  13 designs of Figures 3.18-3.30 (`script09_diagnostic_classifier/tables/diag_*`,
  `thesis_diagnostic_designs.csv`). The August 2026 tables the app shipped before were removed.
- **Chapter 2 (transcriptomics)** already matched the thesis; unchanged.
- **Chapter 4 (multi-omics)** already matched, except Table22 (adalimumab SNF rows added) and
  Table8 (Tao et al. DEG accuracy 0.79-0.859, as the thesis states).
- **Cross-omics** eQTL tables now use the within-sex MR FDR the thesis counts (32 female, 25 male
  MR-supported genes) and the thesis methylation evidence; the thesis's 39-gene Tier 1/Tier 2 table
  and the formal convergence tests (Table 4.5) are bundled. Four older cross-omics tables that no
  screen read were removed.

## Derived files

| File | How it was made from the thesis file |
|---|---|
| methylomics `dmr_{female,male,all}_full.csv` | dmrff results renamed into the app's DMR columns; values unchanged |
| methylomics `mr_estimates_{female,male}.csv` | MR screen estimates plus an `exposure` (= CpG) column |
| methylomics `mr_harmonised_all_cpgs.csv` | `mr_screen_harmonised.rds` written as CSV |
| methylomics `mr_steiger_{female,male}.csv` | `mr_screen_steiger.csv` rows for that stratum's CpGs |
| methylomics `thesis_diagnostic_designs.csv` | index of the 13 designs and their thesis figures |
| cross-omics `cross_omics_eQTL_mQTL_*.csv` | within-sex MR FDR and the thesis DMP/DMR evidence written into the existing table (C5orf44, absent from the thesis table, keeps its earlier methylation values) |
| multi-omics Table22, Table8 | see above |
| multi-omics Table3 candidates | 106 rows of the thesis genome-wide response screen (Chapter 4, folder 09), values identical |
| transcriptomics `GSE89408_raw.rds` | GEOquery object of the GSE89408 series matrix; `reproduce/transcriptomics/02_check_gse89408_raw.R` re-downloads it from GEO and finds the sample annotation identical |
| multi-omics Table4 candidates | 3,092 rows of the full response-driven DMP screen (MULTIOMICS e3f7223, `Table4_response_driven_DMP_full.csv`, Git LFS), values identical |

## Not in the app

Many Chapter 4 analyses (formal tests other than Table 4.5, gene-property adjustment, hold-out
replication, cell-composition robustness, sex-specificity, whole-cohort SNF/MOFA+, external
replication in GSE15258, panel-restricted models) have no screen in the app, so their tables are not
bundled. E-MTAB-6988 is included in the stored diagnostic AUCs but cannot be re-run live in the
Validation module.
