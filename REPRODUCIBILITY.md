# How to reproduce ArthOMix

This page shows, step by step, how to install ArthOMix and repeat the results reported in Chapter 5 of the
thesis *Sex-stratified potential biomarker identification in rheumatoid arthritis* (Sweta Rai, University of
Lethbridge, 2026). Every command can be copied as it is.

**Release used in the thesis:** [`v1.0.1-thesis`](https://github.com/shweta-rai11/ArthOMix-app/tree/v1.0.1-thesis)
(commit `7a5600f`), R 4.4.2, with package versions fixed in [`ArthOMix/renv.lock`](ArthOMix/renv.lock).
Release [`v1.0.2-thesis`](https://github.com/shweta-rai11/ArthOMix-app/tree/v1.0.2-thesis) has the same
analysis code and adds the [software manual](ArthOMix/docs/SOFTWARE_MANUAL.md).

Choose the level you need:

| Level | What you do | What you need |
|---|---|---|
| [A](#level-a-use-the-website-no-installation) | Repeat the case studies on the website | A web browser |
| [B](#level-b-run-the-application-on-your-own-computer) | Run the application on your own computer | Docker, or R 4.4.2 |
| [C](#level-c-repeat-the-case-studies-with-scripts) | Repeat the case studies with scripts, without clicking | R 4.4.2 (level B, option 2) |

---

## Level A: use the website (no installation)

1. Open **[www.arthomix.com](https://www.arthomix.com)**.
2. Download the input files from [`ArthOMix/data/examples/`](ArthOMix/data/examples/).
3. Follow Tutorials 1 to 4 of the [user guide](ArthOMix/docs/USER_GUIDE.md). Each tutorial says which file to
   upload, which settings to choose and which values you should see.
4. Compare your values with the [expected results](#expected-results) below.

---

## Level B: run the application on your own computer

### Step 1. Get the code

Install [Git LFS](https://git-lfs.com) first, because the data files are stored with it. Then run:

```sh
git lfs install
git clone https://github.com/shweta-rai11/ArthOMix-app.git
cd ArthOMix-app
git checkout v1.0.1-thesis
git lfs pull
cd ArthOMix
```

Run every later command from this inner `ArthOMix/` folder.

### Step 2. Install and start the application (option 1 or option 2)

**Option 1: Docker (simplest)**

```sh
docker build -t arthomix .
docker run --rm -p 3838:3838 arthomix
```

Open <http://localhost:3838>. On an Apple Silicon Mac, add `--platform linux/amd64` to both commands.

**Option 2: R and renv**

You need R 4.4.2 and a free GitHub token, because some packages are installed from GitHub:

```sh
export GITHUB_PAT=your_github_token
```

Start R in the `ArthOMix/` folder and run:

```r
install.packages("renv")
renv::restore()     # installs the exact package versions (answer "y"); slow the first time
shiny::runApp()     # opens the application at http://127.0.0.1:7788
```

### Step 3. Repeat the case studies

Follow Tutorials 1 to 4 of the [user guide](ArthOMix/docs/USER_GUIDE.md), as in level A, and compare with the
[expected results](#expected-results).

---

## Level C: repeat the case studies with scripts

The scripts call the application's own functions, so they give the interface's numbers without clicking.
Complete level B, option 2, then run from the `ArthOMix/` folder:

```sh
Rscript reproduce/case_studies/cs1_transcriptomics.R
Rscript reproduce/case_studies/cs2_methylomics.R
Rscript reproduce/case_studies/cs3_crossomics.R      # uses the output of cs1 and cs2, so run it third
Rscript reproduce/case_studies/cs4_multiomics.R
```

The results are written to `reproduce/case_studies/output/`. Open these files:

| Case study | File | What to read |
|---|---|---|
| 1 | `cs1_summary.csv` | `n_sig` in the rows `naive` and `sex_adjusted` |
| 2 | `cs2_summary.csv` | `lambda_gc_before_bacon`, `bacon_inflation`, `dmp_fdr05` |
| 3 | `cs3_summary.csv` | `sig_expression`, `sig_methylation`, `sig_both` |
| 4 | `cs4_diablo_performance_all_runs.csv` | the row `A_sync`: `oof_auc` and `holdout_auc` |

To run the software tests as well (optional):

```sh
Rscript -e 'testthat::test_dir("tests/testthat")'
```

---

## Expected results

| Case study | Data | What you should see |
|---|---|---|
| 1. Transcriptomics | GSE55457 | 14,295 genes tested. RA vs controls: 1,217 significant genes. Adjusted for sex: 257. The women-only model is refused (only 2 of the 12 women are controls) |
| 2. Methylomics | GSE71841 | 485,577 CpGs tested. Genomic inflation 0.74; bacon inflation 0.86. 0 significant CpGs |
| 3. Cross-Omics | Results of 1 and 2 | 233 significant genes in expression (sex-adjusted run), 0 in methylation, 0 integrated genes |
| 4. Multi-Omics | GSE117931 | See the next table. The hold-out result is always "not distinguishable from chance" |

**Case study 4 gives slightly different numbers on different computers.** This is a known defect, disclosed in
Section 5.4.4 of the thesis and not fixed in the release. The 5,000-feature limit in Biomarker Discovery is
applied after every feature has been scaled to the same variance, so the features kept depend on tiny rounding
differences between computers. The conclusion is the same.

| | Website (Linux) | Script on macOS |
|---|---|---|
| Out-of-fold AUROC (95% CI) | 0.917 (0.81–1.00) | 0.887 (0.76–1.00) |
| Hold-out AUROC (95% CI) | 0.667 (0.13–1.00) | 0.778 (0.29–1.00) |
| Verdict | not distinguishable from chance | not distinguishable from chance |

More detail, including earlier values and why they changed, is in
[`reproduce/case_studies/README.md`](ArthOMix/reproduce/case_studies/README.md).

---

## The bundled thesis results (Chapters 2 to 4)

The *Preloaded* data source shows the results of Chapters 2 to 4. Those analyses need large raw data (about
25 GB for methylation alone), so the application ships their results instead of re-running them. To check
them:

- **Where each file comes from:** [`reproduce/provenance/provenance.csv`](ArthOMix/reproduce/provenance/provenance.csv)
  lists all 140 files, the script that produced each one and a checksum.
- **The scripts that produced them:** [`reproduce/original_pipelines/`](ArthOMix/reproduce/original_pipelines/),
  with the run order in [`reproduce/README.md`](ArthOMix/reproduce/README.md).
- **Whether they match the thesis:** run
  `Rscript -e 'testthat::test_file("tests/testthat/test-app-thesis-consistency.R")'`, which checks the files
  against 34 values quoted in the thesis.

The raw data are public (GEO and the GWAS Catalog) but not stored in the repository. To re-run these pipelines
from the beginning, download the data again as described in [`reproduce/README.md`](ArthOMix/reproduce/README.md).

---

## If something does not match

Open a [GitHub issue](https://github.com/shweta-rai11/ArthOMix-app/issues) and include:

- the release or commit (`git rev-parse HEAD`);
- how you ran ArthOMix (website, Docker or R);
- your operating system and processor (for example, macOS on Apple Silicon);
- the parameter table that the application shows next to the result.
