# Where every bundled file in `data/preloaded/` comes from

`provenance.csv` lists all 146 files under `data/preloaded/`. For each one it gives the analysis
repository and commit (or Dropbox folder) holding a byte-identical copy, the path there, the script
that wrote it, and its SHA-256. The scripts themselves, at exactly those commits, are copied into
`reproduce/original_pipelines/<repository>@<commit>/`, because three of the source repositories
(METHYLOMICS, MULTIOMICS, Research_Q2_TRANSCRIPTOMICS_sexstratified) are private.

Re-check at any time:

```
python3 reproduce/provenance/verify_provenance.py --repos <folder with the repo clones> \
        --dropbox ~/Library/CloudStorage/Dropbox
```

## Summary

| Status | Files | Source |
|---|---|---|
| Byte-identical to a git-tracked output | 114 | METHYLOMICS 8364c0c (61), MULTIOMICS e3f7223 (34), Research_Q2_TRANSCRIPTOMICS_sexstratified 51aecc7 (16), TRANSCRIPTOMICS 782b258 (3) |
| Byte-identical to a file in Dropbox | 11 | `THESIS_SWETA_28_MAY/Thesis_chapters/Research_Q2/Q3/Q4…` (the folders the app copied its data from on 2026-08-25) |
| Intentionally different from the source | 2 | `cross_omics_eQTL_mQTL_{combined,female}.csv`, corrected in this repository on 2026-12-03 (B-017) |
| Same name and size in Dropbox, not yet hash-checked | 14 | online-only Dropbox files that did not download on 2026-12-04; rerun the script with `--dropbox` once Dropbox syncs |
| No source found | 5 | see below |

Byte-identical means the SHA-256 of the bundled file equals the source file's (for Git LFS
files, the LFS object id). Nothing was regenerated to produce this table.

## Methylomics: the bundled tables are the August 2026 run

All 61 methylomics tables match METHYLOMICS at the 2026-08-12 commits (f9fff84 / 8364c0c). On
2026-09-11 (commit 9016761) the feature-selection, Mendelian-randomisation and diagnostic-classifier
stages (`script07`, `script08`, `script09`) were re-run after a leakage correction; 34 of those
tables changed. The application still ships the August versions. For example, the female random
forest external AUC (GSE111942) is 0.791 in the bundled `diagnostic_panel_auc_female.csv` and 0.378
in the corrected re-run. The stages `script01`–`script05` are identical in both commits.

## No source found

- `methylomics/tables/script03_dmp_sva_sexstratified/tables/dmp_all_full.csv`: No source found in GitHub repos, Dropbox, OneDrive or iCloud. Added in app commit 8cff17c (2026-08-28) from the then-local Research_Q3 copy. Not the same analysis as METHYLOMICS 04_DIFFERENTIAL_METHYLATION_SVA/TABLE/dmp_combined_full.csv (t-statistic r = 0.90).
- `methylomics/tables/script03_dmp_sva_sexstratified/tables/gene_panel_all.csv`: No source found (same as dmp_all_full.csv).
- `methylomics/tables/script04_dmr_sexstratified/tables/dmr_all_full.csv`: No source found (same as dmp_all_full.csv).
- `multiomics/tables/summary/Table3_response_driven_DEG_candidates.csv`: No file of this name or size found. Probably a filtered subset of the output of MULTIOMICS analyses/data_preparation/scripts/05_response_driven_discovery.R (which writes Table3_response_driven_DEG_full.csv), but the filter is not recorded and this was not checked.
- `multiomics/tables/summary/Table4_response_driven_DMP_candidates.csv`: As Table3_response_driven_DEG_candidates.csv (DMP side).
