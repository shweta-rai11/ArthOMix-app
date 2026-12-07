# ArthOMix user guide and tutorials

This guide shows how to start ArthOMix, how the interface is organised, what input files it accepts, and how to reproduce four worked analyses click by click. You do not need to program in R to follow it. More detail on every sub-module is in [SUBMODULE_REFERENCE.md](SUBMODULE_REFERENCE.md). The scientific discussion of the worked analyses is in [CASE_STUDIES.md](CASE_STUDIES.md).

## 1. What ArthOMix is

ArthOMix is an R Shiny web application for sex-aware analysis of gene expression (transcriptomics) and DNA methylation (methylomics) data. It runs in a web browser. You load a data matrix and a sample table, choose a comparison and how sex is handled, and the application fits the model and shows tables and plots. Two further modules combine the two data types: Cross-Omics joins result tables from separate cohorts, and Multi-Omics models expression and methylation measured in the same people.

What you need:

- A computer with either Docker, or R 4.4.2 with the `renv` package.
- Git and Git LFS. The example data are stored with Git LFS.
- A modern web browser.
- For the tutorials: the example files in `data/examples/` (they come with the repository).

All file paths in this guide are relative to the app root. The app root is the inner `ArthOMix/` folder, the one that contains `global.R`.

## 2. Getting started

### 2.1 Hosted app

The repository README does not give a public address. It states that the app is not currently deployed behind a permanent public URL and should be run locally. Use one of the two local routes below.

### 2.2 Get the code and the data

1. Install Git LFS, then enable it. Do this before cloning.

   ```bash
   git lfs install
   ```

2. Clone the repository (address from the README, Links section: `github.com/shweta-rai11/ArthOMix-app`).

   ```bash
   git clone https://github.com/shweta-rai11/ArthOMix-app.git
   ```

3. If you cloned before enabling Git LFS, fetch the large files now, from inside the cloned folder.

   ```bash
   git lfs pull
   ```

4. Move into the app root. Every later command is run from here, because the app finds its data relative to the current folder.

   ```bash
   cd ArthOMix
   ```

### 2.3 Route A: Docker

```bash
docker build -t arthomix .
docker run --rm -p 3838:3838 arthomix
```

Then open `http://localhost:3838` in the browser.

### 2.4 Route B: local R with renv

Set a `GITHUB_PAT` environment variable first (any token with public read access); several packages come from GitHub and the restore can otherwise hit its rate limit. Then start R in the app root and run:

```r
renv::restore()
shiny::runApp()
```

The app opens at `http://127.0.0.1:7788` (port 3838 is for Docker only).

The app has no login. Do not expose a running instance on a public network address.

## 3. The interface in five minutes

![Home page](figures/ref_1.png)

*Home page: navigation bar, the Start an analysis button, and the eight guided steps. In the current version the "Analysis design" card reads "Sex-stratified • Sex-adjusted (pooled) • Sex-interaction".*

### 3.1 Navigation bar and modules

The bar at the top has six entries.

| Entry | What it is for |
|---|---|
| **Home** | Start page with **Start an analysis**, **Explore Modules** and a search box |
| **Modules** | Overview of the four modules |
| **Transcriptomics** | Gene expression: differential expression, WGCNA, candidates, models |
| **Methylomics** | DNA methylation: QC, differential methylation (DMPs, DMRs), models |
| **Cross-Omics** | Joins expression and methylation *result tables*; the samples need not be the same people |
| **Multi-Omics** | Joint models (DIABLO, SNF, MOFA) on expression and methylation from the *same* people |

### 3.2 The sidebar

Each module has a sidebar on the left. It is the only navigation inside a module.

- **Transcriptomics** and **Methylomics** show **Custom Analysis Design**, then a list headed **On this page** with **Dataset** and every analysis page you have opened, then **Add analyses**.
- **Cross-Omics** shows **Dataset**, **Custom Analysis Design** and **Sub-modules**. **Multi-Omics** shows **Dataset Workspace**, **Custom Analysis Design** and **Sub-modules**.
- **Add analyses** (or **Sub-modules**) opens a catalogue of cards, one per analysis. Each card has an **Add** button. Press it and the page opens and appears in the sidebar; the button then reads **Added**. Press it again to remove the page.

Once a guided analysis is set up, the Transcriptomics and Methylomics sidebars group the pages under the eight step names. A page can carry a small state tag:

| Tag | Meaning |
|---|---|
| (no tag) | Ready to run |
| **Locked** | Something it needs is missing. Hover over the row to read the reason |
| **Done** | A result is stored for this page |
| **Stale** | A result exists but a setting it depends on has changed; run it again |

### 3.3 "Start an analysis": the guided workflow

Press **Start an analysis** on the Home page. A dialogue asks **Which omics layer?** Choose one and press **Start**. Transcriptomics and Methylomics are walked step by step. Cross-Omics and Multi-Omics open their own page.

A bar titled "Start an analysis · (layer) · Step n of 8" then stays on screen, with **Back**, **Continue**, **Hide** and **Exit guide**.

| Step | Name | What happens |
|---|---|---|
| 1 | Choose data | Load a dataset on the Dataset page |
| 2 | Choose analysis | Pick which analyses to run, confirm the comparison, pick the sex design |
| 3 | Check samples | Review group and sex counts, then press **Lock this design** |
| 4 | Run analysis | **Run analysis** presses the page's own run button with the locked settings |
| 5 | Explore biomarkers | Narrow results to candidates; enrichment |
| 6 | Biomarker modeling | Consensus panel and classifier |
| 7 | Validate | Independent cohort, other tissue, other ancestry |
| 8 | Interpret biomarkers | Biomarker Card with all saved results |

**Lock this design** is the button on step 3. It confirms the dataset, the comparison and the sex design. If you later change the design, pages that depended on it are tagged **Stale**.

In step 2 the field **Sex analysis** offers three options:

| Option | What is fitted |
|---|---|
| **Pooled** | All samples in one model, adjusted for sex |
| **Stratified** | The same comparison run separately in each sex |
| **Sex-interaction** | A formal test of whether the disease effect differs between the sexes (diagnosis-by-sex interaction) |

An option that the data cannot support is listed with the reason and cannot be selected.

The guide is optional. Every page can also be opened and run by hand, which is what the tutorials below do.

### 3.4 Downloads and analysis records

Each result page has its own download buttons next to the table or plot, for example **Download CSV** and **Download volcano plot (PNG, 7×6in @ 300dpi)** on the Differential Expression page. The Differential Expression page and the DMP tab of the methylation page also have **Download analysis record (.json)**. This file records the settings and inputs of the run. Keep it with the results.

## 4. Input files

### 4.1 Formats

| File | Layout | First column | Other columns | Example |
|---|---|---|---|---|
| Expression matrix | Features (genes or probes) in rows, samples in columns | Feature ID | One numeric column per sample | `data/examples/transcriptomics_upload/probelevel/GSE55457_probe_expression_matrix.csv` |
| Sample metadata | One row per sample | Sample ID, identical to the matrix column names | Group, sex, and any covariates | `data/examples/transcriptomics_upload/probelevel/GSE55457_sample_metadata.csv` (columns `sample`, `group`, `sex`, `dataset`) |
| Feature annotation (optional) | One row per probe | Probe ID | Gene symbol | `data/examples/transcriptomics_upload/probelevel/GPL96_probe_to_gene_annotation.csv` (columns `probe`, `gene_symbol`) |
| Methylation matrix | CpG probes in rows, samples in columns | Probe ID (`cg…`) | Beta values (0 to 1) or M-values | `data/examples/methylomics_upload/gse71841_expression_matrix.csv` |
| Methylation sample sheet | One row per sample | Sample ID | Group, sex, batch | `data/examples/methylomics_upload/gse71841_sample_metadata.csv` |
| Multi-omics matrices | One file per data type; the same sample IDs in both | Feature ID (gene or CpG) | One column per sample | `data/examples/multiomics_upload/geo_multiomics/GSE117931_exp.csv`, `GSE117931_meth.csv`, `GSE117931_sample.csv` |

The Differential Expression page reads CSV, TSV, TXT, XLSX and RDS. The Methylomics Dataset page reads CSV, TSV, TXT and RDS, or raw IDAT files. For expression uploads you must state the **Data type**: **Raw counts**, **Normalized (TPM/FPKM/CPM)** or **Already log-transformed**. For methylation uploads you must state the **Dataset type** (array) and the **Input scale**.

### 4.2 What the upload checks refuse

The application checks a file before using it. These are the main refusals and the text shown.

| Situation | Message shown (start) |
|---|---|
| A results table uploaded instead of an expression matrix | "This looks like a differential-expression results table (columns like logFC/p-value/padj/baseMean), not a sample-level expression matrix." |
| **Raw counts** selected, matrix has negative values | "\"Raw counts\" is selected, but this matrix has negative values." |
| **Normalized (TPM/FPKM/CPM)** selected, matrix looks like raw counts | "\"Normalized (TPM/FPKM/CPM)\" is selected, but this looks like raw, un-normalized sequencing counts" |
| Methylation: **Beta values (0-1)** selected, values outside 0 to 1 | "\"Beta values (0-1)\" is selected as the input scale, but N% of the values fall outside 0-1." |
| Methylation: a non-numeric column after the first | "Every column after the first must be numeric." |
| Multi-Omics: file does not look like the chosen omics type | "(label): rejected. … Supported types are Transcriptomics and DNA Methylomics" |
| Multi-Omics: the two files do not hold the same patients | "Expression and methylation data must share the same patient IDs. If your patient IDs differ, use Cross-Omics instead." |

A methylation matrix uploaded with samples in rows is not refused. It is turned round automatically and a note says so.

## 5. Tutorial 1: Transcriptomics (GSE55457)

**Question.** Which genes differ between rheumatoid arthritis (RA) and control synovial tissue, and how much of the answer depends on sex?

**Data.** GSE55457: 23 samples, 13 RA and 10 controls (HC); 12 female, 11 male.

**Files** (all in `data/examples/transcriptomics_upload/probelevel/`):

- `GSE55457_probe_expression_matrix.csv`
- `GSE55457_sample_metadata.csv`
- `GPL96_probe_to_gene_annotation.csv`

### Part A: unadjusted comparison

1. In the navigation bar, click **Transcriptomics**.
2. In the sidebar, click **Add analyses**.
3. Find the card **Differential Expression** and press **Add**. The page opens.
4. In the **Data source** box, select **Upload your own data**.

   > **Upload here, not on the Dataset page.** Transcriptomics has two upload places. The **Dataset** page (sidebar, *Choose data*) loads a matrix and metadata as they are, for every transcriptomics page; it has no box for a probe annotation file, so a probe-level matrix stays at probe level. The **Differential Expression** page has its own upload with a third box, **Feature annotation**, which maps probe IDs to gene symbols before the test. GSE55457 is probe-level (Affymetrix GPL96), so upload it here. If you load it on the Dataset page instead, the run is done per probe (22,283 features, 2,319 significant; the volcano plot is labelled with IDs such as `214040_s_at`) and does not match this tutorial.

5. Under **Data type**, keep **Normalized (TPM/FPKM/CPM)**.
6. Under **Expression matrix**, choose `GSE55457_probe_expression_matrix.csv`.
7. Under **Sample metadata**, choose `GSE55457_sample_metadata.csv`.
8. Under **Feature annotation (optional)**, choose `GPL96_probe_to_gene_annotation.csv`.
9. Check the column mapping that appears. **Sample ID column** should be `sample`. **Feature/probe ID column** should be `probe`. **Gene symbol column** should be `gene_symbol`.
10. In the **Contrast** box, check these settings. They are the defaults.

    | Field | Value |
    |---|---|
    | **Method** | limma (microarray, log-scale, or already-normalised data) |
    | **Contrast column** | `group` |
    | **Second column (optional)** | (none) |
    | **Reference level** | `HC` |
    | **Comparison level** | `RA` |
    | **Adjusted p-value cutoff** | 0.05 |
    | **Absolute log2 fold-change cutoff** | 0.5 |
    | **How the fold-change cutoff is applied** | Filter after testing |

11. Press **Run differential expression**.

**Expected result.** The **Result** box shows "Contrast: RA vs HC (group) (n = 13 vs 10, limma)" and "Model: ~0 + group". It reports **14,295** genes tested and **1,217** significant: **530 upregulated**, **687 downregulated**. A volcano plot, a heatmap and the result table follow.

### Part B: sex as a covariate

12. Set **Second column (optional)** to `sex`. Two options appear below it.
13. Select **Adjust for this column as a covariate**.
14. Press **Run differential expression**.

**Expected result.** "Contrast: RA vs HC (group) adjusted for sex", "Model: ~0 + group + sex". 14,295 genes tested, **257** significant: **119 upregulated**, **138 downregulated**. The count fell from 1,217 to 257 because sex and disease are confounded in this cohort.

### Part C: one sex at a time

15. Select **Filter to one level of this column**. Set **Restrict to** to `F`.
16. Press **Run differential expression**.

**Expected result.** No model is fitted. The page shows: "Each level needs at least 3 samples in this contrast to fit a model." Only 2 of the 12 women are controls.

17. Set **Restrict to** to `M` and press **Run differential expression**.

**Expected result.** "RA vs HC (group) (sex = M) (n = 3 vs 8, limma)". 14,295 genes tested, **22** significant: 1 upregulated, 21 downregulated.

18. To save the output, press **Download CSV** and **Download analysis record (.json)** under the table.

Keep the browser tab open if you want to do Tutorial 3. It uses the runs from Parts A and B.

**Variations.** Without the annotation file the analysis is done per probe: 22,283 features tested, 2,319 significant in the unadjusted run. If you select **Raw counts** and run limma, the run is refused (see Troubleshooting).

## 6. Tutorial 2: Methylomics (GSE71841)

**Question.** Which CpG sites differ between RA and control CD4+ T cells, and does the answer depend on the adjustment method?

**Data.** GSE71841: Illumina 450K array, 24 samples, 12 RA and 12 controls.

**Files:** `data/examples/methylomics_upload/gse71841_expression_matrix.csv` (beta values, about 216 MB) and `data/examples/methylomics_upload/gse71841_sample_metadata.csv`.

![Methylomics Dataset page](figures/ref_4.png)

*Methylomics Dataset page. The upload box is on the right.*

### Part A: load the data

1. In the navigation bar, click **Methylomics**. The **Dataset** page is shown.
2. Go to the box **Upload your own data**.
3. **File format**: keep **Beta/M-value matrix (CSV/TSV/RDS)**.
4. **Dataset type**: change it from EPIC to **450K**.
5. **Input scale**: keep **Beta values (0-1)**.
6. Under **Methylation matrix**, choose `gse71841_expression_matrix.csv`. Wait for the upload bar to finish. This file is large.
7. Under **Sample sheet**, choose `gse71841_sample_metadata.csv`.
8. Check the preview line: "Read gse71841_expression_matrix.csv: 485,577 probes x 24 samples. Sample sheet: 24 row(s)."
9. Check the column mapping. **Sample ID column** = `sample`, **Group / diagnosis column** = `group`, **Sex column (optional)** = `sex`, **Batch column (optional)** = `dataset`.
10. Press **Upload Data**.
11. A dialogue titled **Data loaded** appears. Press **OK**.

**Expected result.** The page reports "Loaded 485,577 probes across 24 samples." The cohort card shows 9 women and 3 men in each group.

### Part B: plain limma (DMP tab)

12. In the sidebar, click **Add analyses**. On the card **Differential Methylation (DMPs)**, press **Add**.
13. The page has two tabs, **SVA** and **DMP**. Click **DMP**.
14. Leave every setting at its default: sex **All samples**, **Group column** `group`, **Reference group** `HC`, **Comparison group** `RA`, **Adjusted p-value (FDR) threshold** 0.05, **Absolute Δβ threshold** 0, **Minimum valid (non-missing) sample %** 80, no covariates, SNP filter unticked.
15. Press **Run DMP Analysis**. Wait; all 485,577 probes are tested.

**Expected result.** "Model: Methylation ~ group". 485,577 CpGs tested, genomic inflation factor λ = **0.58**, **0** significant. The page says "No DMPs passed the selected FDR and Δβ thresholds." It also notes that Type I/II probe-design bias was detected.

### Part C: surrogate variables and bacon (SVA tab)

16. Click the **SVA** tab. Leave the same defaults.
17. Press **Run SVA-adjusted Analysis**. This is slower than Part B.

**Expected result.** "Model: Methylation ~ group + 2 surrogate variable(s)". Genomic inflation factor **0.74**; bacon estimates an inflation of **0.86** and a bias of **-0.125**. The card line **P-values** reads "limma p-values used: bacon correction is applied only with at least 40 samples (this analysis has 24) ...", and notes below it say that the groups are small. 485,577 CpGs tested, **0** significant.

![SVA tab result](figures/cs_1.png)

*SVA tab for GSE71841: genomic inflation, the note that limma p-values were used (fewer than 40 samples), the Q-Q plot and the summary cards (485,577 tested, 0 significant).*

18. Press **Download filtered CSV** and **Download analysis configuration** to save the result.

Both tabs give 0 positions. Do Part C last if you continue to Tutorial 3: Cross-Omics uses the most recent methylation run.

## 7. Tutorial 3: Cross-Omics (results of Tutorials 1 and 2)

**Question.** Which genes are significant in both the expression result and the methylation result?

**Before you start.** Tutorials 1 (Parts A and B) and 2 (Part C last) must have been run in the same browser session. Do not reload the page. The two cohorts share no individuals; this module joins result tables by gene.

1. In the navigation bar, click **Cross-Omics**.
2. In the sidebar, click **Sub-modules**. On the card **Expression and Methylation**, press **Add**.
3. In the **Data source** card, select **Use live Transcriptomics/Methylomics session results**.
4. Set **Transcriptomics DGE run** to **RA vs HC (group) adjusted for sex**. The list defaults to the most recent run, so choose this one deliberately.
5. Check the line below: Methylomics: "RA vs HC (All samples; SVA + bacon)" (latest live DMP run this session).
6. Press **Use live results**.
7. Click the **Integration** tab. Keep the thresholds: **Min |log2FC|** 0.585, **Max expression FDR** 0.05, **Min |Δβ|** 0.02, **Max methylation FDR** 0.05.
8. Keep **Methylation aggregation (multiple CpGs/gene)** at **Mean Δβ across CpGs; gene p-value: Simes**.
9. Press **Run Integration**.

**Expected result.** The validation panel says "Input data passed all validation checks." It lists 14,295 genes, 365,860 CpG records and 11,765 transcriptomic genes with methylation annotation. Sample matching reads "Not available (unpaired)", which is correct here. The cards show:

| Card | Value |
|---|---|
| Genes analyzed | 22,525 |
| Significant DEGs | 233 |
| Significant DMGs | 0 |
| Integrated genes | 0 |

There are no significant DMGs because the SVA tab of Tutorial 2 gives no significant CpG with the current version. The DEG count is 233, not 257, because this page uses a fold-change threshold of 0.585 instead of 0.5.

![Cross-Omics result](figures/cs_2.png)

*Status bar, validation checklist and summary cards after step 9 (mean aggregation): 22,525 genes, 233 significant DEGs, 0 significant DMGs, 0 integrated genes.*

10. Change the aggregation to **CpG with the smallest FDR** and press **Run Integration** again.

**Expected result.** 233 significant DEGs, **0** significant DMGs, 0 integrated genes.

The application does not compute how many shared genes are expected by chance; see [CASE_STUDIES.md](CASE_STUDIES.md) for that calculation.

11. Click the **Quadrant plot** tab to see gene-level Δβ against log2 fold-change.

12. Repeat steps 4 to 10 with **Transcriptomics DGE run** set to **RA vs HC (group)** (the unadjusted run).

**Expected result.** 1,051 significant DEGs, 0 significant DMGs and 0 integrated genes with either aggregation.

13. Open the **Export** tab and press **Results (CSV)** to save the gene table.

## 8. Tutorial 4: Multi-Omics (GSE117931)

**Question.** Can expression and methylation together separate systemic sclerosis (SSc) from controls (NC), and does the result hold on samples kept aside?

**Data.** GSE117931: 37 people with both data types, 18 SSc and 19 controls.

**Files** (all in `data/examples/multiomics_upload/geo_multiomics/`): `GSE117931_exp.csv`, `GSE117931_meth.csv`, `GSE117931_sample.csv`.

### Part A: build the dataset

1. In the navigation bar, click **Multi-Omics**. The **Dataset Workspace** page is shown.
2. Select **Upload Dataset**.
3. In the box **Dataset 1 (required)**: keep **Omics type** at **RNA-seq / Transcriptomics**. Under **File (CSV, TSV, TXT, XLSX, or RDS)**, choose `GSE117931_exp.csv`. Under **Sample metadata for this dataset (optional, CSV, first column = sample ID)**, choose `GSE117931_sample.csv`.
4. In the box **Dataset 2 (required)**: keep **Omics type** at **Methylation**. Under **File**, choose `GSE117931_meth.csv`. No metadata file is needed here.
5. Each box shows a note that the file looks like Feature x Sample orientation and that the orientation was set accordingly. Leave it.
6. Press **Validate Datasets**.

**Expected result.** On the **Preview and Validate** tab: Dataset 1 has 37 samples and 20,815 features; Dataset 2 has 37 samples and 20,000 features. Both are marked Ready.

7. Click the **Sample Matching** tab. Keep **Exact Sample ID**. It reports 37, 37 and 37 common across all.
8. Click the **Preprocessing** tab. Leave the normalisation choices as shown and press **Apply normalization, filtering, and scaling**.
9. Click the **Compatibility and Activate** tab.

**Expected result.** "Overall status: READY". The cohort table shows NC: 14 female, 5 male; SSc: 11 female, 7 male. A warning says the male NC group has only 5 samples.

10. Press **Use Selected Datasets for Multi-Omics Analysis**.

**Expected result.** "Active analysis dataset: Dataset 1 + Dataset 2 (2 datasets, 37 matched samples)."

### Part B: Biomarker Discovery (DIABLO)

11. In the sidebar, click **Sub-modules**. On the card **Biomarker Discovery**, press **Add**.
12. On the **Setup** tab, set **Outcome variable** to `group`. This matters: the selector starts on the first metadata column, `sample`.
13. Check the data check table: 37 samples x 5,000 features for each block, 2 classes, "DIABLO eligibility: Ready".
14. Click the **Model** tab. Leave the defaults: component tuning ticked, **Number of components (ncomp)** 3, keepX `20,10` for both blocks, design 0.1, **M-fold CV** with **Number of folds** 5 and **Repeats** 5, **Random seed** 1, **Hold-out fraction (0 = none)** 0.2.
15. Press **Run analysis**. The analysis runs in a separate process: a status line shows the elapsed time and a **Cancel** button, and the run is stopped automatically after 20 minutes. It is finished when the status reads "Finished - see the Signature/Performance/Stability/Integration/Plots tabs."
16. Click the **Performance** tab.

**Expected result.**

| Item | On www.arthomix.com (7 December 2026) | Repository script on macOS |
|---|---|---|
| Components chosen | 1 (keepX 20 and 20) | 1 (keepX 20 and 20) |
| Balanced error rate (cross-validated) | 0.171 | 0.204 |
| Overall error rate | 0.168 | 0.200 |
| AUROC table, NC vs SSc (5 folds x 5 repeats, n = 31) | 0.917, 95% CI 0.81 to 1.00 | 0.887, 95% CI 0.76 to 1.00 |
| ROC plot label (single 5-fold pass) | AUC = 0.912 | AUC = 0.842 |
| Sealed hold-out, 6 samples (NC 3, SSc 3) | AUROC 0.667, 95% CI 0.13-1.00, balanced error rate 0.333 | AUROC 0.778, 95% CI 0.29-1.00, balanced error rate 0.167 |

In both cases the hold-out box states: "The confidence interval includes 0.5 - performance is not distinguishable from chance on these samples."

**Why the two columns differ (known defect).** The variance-ranked cap of 5,000 features per block is applied after **Apply normalization, filtering, and scaling** has scaled every feature to unit variance. All features then have the same variance, so which 5,000 are kept is decided by rounding differences of about 10^-15, and these differ between computers. The selected features, and with them the estimates, therefore depend on the computer that runs the analysis (the web server runs Linux; the script values come from macOS). Expect the values of the left column on the website and the values of the right column from a local run on macOS; the conclusion is the same.

![Performance tab](figures/cs_3.png)

*Performance tab of Biomarker Discovery on www.arthomix.com (7 December 2026, release v1.0.1-thesis): cross-validated error rates and AUROC table (0.917, 95% CI 0.81-1.00), cross-validated ROC (AUC = 0.912) and the sealed hold-out box (AUROC 0.667, 95% CI 0.13-1.00, balanced error rate 0.333, "not distinguishable from chance").*

17. Click the **Signature** tab. It lists 20 transcriptomic and 20 methylomic features. Press **Download signature (CSV)** to save them.

### Part C: SNF Clustering

18. In the sidebar, click **Sub-modules**. On the card **SNF Clustering**, press **Add**.
19. The **Data** tab should report 2 modalities and 37 matched patients.
20. Click the **SNF Setup** tab. Leave the defaults (K 11, Alpha 0.5, T 20, **Number of clusters** 2, **Random seed** 1).
21. Press **Run SNF Clustering**.
22. Click the **Clusters** tab.

**Expected result.** 2 clusters of 23 and 14 patients. "Cluster stability: Moderately stable (mean ARI = 0.65 across 20 resamples)".

23. Click the **Clinical** tab. Under **Select variable(s) to test**, tick `group` and `sex`.

**Expected result.** Fisher's exact test: `group` p = 0.0000291; `sex` p = 1. The clusters follow disease status, not sex.

## 9. Reproducing the tutorials with scripts

The same four analyses can be run without a browser. The scripts call the application's own functions. Run them from the app root after the packages have been restored.

The release reported in the thesis is tagged `v1.0.1-thesis` (commit `7a5600f`); run `git checkout v1.0.1-thesis` after cloning. The earlier tag `v1.0.0-thesis` has the same analysis code but an older version of the case-study 4 script.

```bash
Rscript reproduce/case_studies/cs1_transcriptomics.R
Rscript reproduce/case_studies/cs2_methylomics.R
Rscript reproduce/case_studies/cs3_crossomics.R      # needs the outputs of cs1 and cs2
Rscript reproduce/case_studies/cs4_multiomics.R
```

Results are written to `reproduce/case_studies/output/`. This folder is not part of the repository and the scripts stop if it is missing, so create it first. To write somewhere else, set the `CS_OUT_DIR` environment variable to an existing folder.

A second set of scripts drives the real interface in a headless browser. The numbers in this guide come from those runs.

```bash
LANG=en_US.UTF-8 NOT_CRAN=true Rscript reproduce/case_studies/gui_20261008/<script>
```

Replace `<script>` with `cs23d.R` (Tutorials 1 to 3), `cs1sens.R` (Tutorial 1 variations), `cs4b.R` or `cs4snf.R` (Tutorial 4). Output goes to `reproduce/case_studies/output/gui/` (override with `CS_GUI_OUT`). The captured panel texts are in `reproduce/case_studies/gui_20261008/panel_text/`.

## 10. Troubleshooting

| What you see | Cause | What to do |
|---|---|---|
| The app stops at start-up and names files that are "Git LFS pointer stubs" | The large data files were not downloaded | Run `git lfs pull` in the repository, then start again |
| `renv::restore()` fails on GitHub packages | GitHub rate limit | Set `GITHUB_PAT` and run it again |
| The browser shows nothing at port 3838 | You started the app from R, not Docker | Open `http://127.0.0.1:7788` |
| "Each level needs at least 3 samples in this contrast to fit a model." | One group has fewer than 3 samples after filtering | Remove the filter, or adjust for the column instead of filtering |
| "The covariate column has only one level left in this contrast." | The covariate does not vary in the selected samples | Choose **Filter to one level of this column**, or another column |
| "This data looks like raw, non-negative, un-normalised values … If this is raw RNA-seq count data, pick DESeq2 instead" | limma was run on data declared as **Raw counts** | Select the correct **Data type**, or choose DESeq2 for real count data |
| **Upload Data** is greyed out (Methylomics) | No matrix chosen, or the column mapping is incomplete | Choose the matrix and check **Sample ID column** and **Group / diagnosis column** |
| "Run Differential Expression in Transcriptomics first." / "Run DMP Analysis in Methylomics first." | Cross-Omics found no live results | Run Tutorials 1 and 2 in the same session; do not reload the page |
| "No Transcriptomics data loaded - go to the Cross-Omics \"Dataset\" tab first." | **Run Integration** was pressed before **Use live results** | Press **Use live results**, then run again |
| "Add at least two datasets and click \"Validate Datasets\" first." | Multi-Omics tabs opened before validation | Upload both files and press **Validate Datasets** |
| In Biomarker Discovery, **Classes to include** does not list NC and SSc | **Outcome variable** is still on its starting value, `sample` | Set it to `group` |
| A sidebar row is tagged **Locked** | A required dataset or earlier result is missing | Hover over the row to read what is needed |
| A sidebar row is tagged **Stale** | A setting changed after the result was made | Open the page and run it again |

If a problem is not listed here, look up the page in [SUBMODULE_REFERENCE.md](SUBMODULE_REFERENCE.md).
