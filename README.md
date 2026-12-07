<p align="center">
  <img src="docs/logo.png" alt="ArthOMix logo" width="220">
</p>

<h1 align="center">ArthOMix</h1>

<p align="center">
  Interactive single- and multi-omics analysis for rheumatoid arthritis research, with sex-aware designs built in.<br>
  <a href="https://www.arthomix.com"><b>www.arthomix.com</b></a> ·
  <a href="ArthOMix/docs/USER_GUIDE.md">User guide</a> ·
  <a href="ArthOMix/docs/SOFTWARE_MANUAL.md">Software manual</a> ·
  <a href="REPRODUCIBILITY.md">Reproducibility</a> ·
  <a href="https://github.com/shweta-rai11/ArthOMix-app/releases/tag/v1.0.1-thesis">Release v1.0.1-thesis</a>
</p>

---

## About

ArthOMix is an R Shiny application that takes expression and DNA methylation data through a complete
analysis in the browser, without programming. Data can be uploaded, retrieved from NCBI GEO by accession,
or taken from bundled reference datasets. Every module offers the three sex-analysis designs used in the
accompanying thesis: sex-stratified, sex-adjusted (pooled) and formal sex-by-disease interaction.

ArthOMix was developed as part of the PhD thesis *Sex-stratified potential biomarker identification in
rheumatoid arthritis* (Sweta Rai, Department of Biological Sciences, University of Lethbridge, 2026).
Chapter 5 of the thesis describes the application and four case studies run with it.

## Modules

| Module | What it does |
|---|---|
| **Transcriptomics** | Quality control, differential expression (limma, edgeR), WGCNA co-expression modules, enrichment, candidate-gene selection, diagnostic models with external validation, nomogram |
| **Methylomics** | Quality control and normalisation, differential methylation (DMPs, with surrogate-variable and bacon options; DMRs), WGCNA, candidate CpGs, diagnostic models, external validation |
| **Cross-Omics** | Integration of expression and methylation result tables: gene-level concordance, quadrant plots, biomarker convergence, Mendelian randomisation and colocalisation |
| **Multi-Omics** | Matched-sample integration with DIABLO, similarity network fusion (SNF) and MOFA+, with a sealed hold-out for honest performance estimates and a Biomarker Card summarising the evidence |
| **ArthOChat** | An assistant that explains the results on screen; sample identifiers are never sent to the language model |

Each analysis records the parameters and package versions it used, so a result can be reported and repeated.

## Getting started

### Use the web application

Open **[www.arthomix.com](https://www.arthomix.com)**. No installation or login is needed. Results are kept
only for the browser session, so download what you want to keep. The
[user guide](ArthOMix/docs/USER_GUIDE.md) walks through four tutorials with public data, the
[software manual](ArthOMix/docs/SOFTWARE_MANUAL.md) explains every module tab by tab with screenshots, and the
[sub-module reference](ArthOMix/docs/SUBMODULE_REFERENCE.md) describes every page.

### Run it on your own computer

ArthOMix is a Shiny application, not an installable R package: clone the repository and run it in place.

**Requirements**

- [Git LFS](https://git-lfs.com). Large data files are stored with Git LFS. Run `git lfs install` before
  cloning, or `git lfs pull` afterwards. If a file is still an LFS pointer, the application stops at start-up
  and names the file.
- Either Docker, or R 4.4.2 with the packages pinned in [`ArthOMix/renv.lock`](ArthOMix/renv.lock).
- For the R route, a `GITHUB_PAT` environment variable (any token with public read access). Several pinned
  packages are installed from GitHub, and unauthenticated requests are rate-limited.

Always work from the inner `ArthOMix/` folder: the application finds its data relative to that folder.

```sh
git lfs install
git clone https://github.com/shweta-rai11/ArthOMix-app.git
cd ArthOMix-app/ArthOMix
git checkout v1.0.1-thesis        # optional: the exact release reported in the thesis
```

**Option A: Docker**

```sh
docker build -t arthomix .
docker run --rm -p 3838:3838 arthomix
```

Then open <http://localhost:3838>. The build starts from a published base image that already contains
R 4.4.2 and every package in `renv.lock`, so it takes minutes. To build the packages from source instead
(about two hours):

```sh
docker build -t arthomix-base -f deploy/huggingface/Dockerfile.base .
docker build -t arthomix --build-arg BASE_IMAGE=arthomix-base .
```

The base image is `linux/amd64`. On an Apple Silicon Mac, add `--platform linux/amd64` to both commands;
the application then runs under emulation and is slower.

**Option B: R and renv**

```r
# from the ArthOMix/ folder
renv::restore()
shiny::runApp()
```

The application opens at <http://127.0.0.1:7788> (set in `ArthOMix/.Rprofile`).

**Security note.** A local instance has no login. Do not expose it on a public network address; for remote
access use an SSH port-forward, as described in [`deploy/README.md`](deploy/README.md).

## Data

| Route | Description |
|---|---|
| Upload | Your own expression or methylation matrices with sample metadata (CSV, TSV, TXT, XLSX or RDS). Example files are in [`ArthOMix/data/examples/`](ArthOMix/data/examples/) |
| GEO | Retrieval of a public series by accession (series matrix) |
| Preloaded | The rheumatoid arthritis reference datasets and precomputed results of the thesis, for exploring the application without external data |

Each data route is kept separate, so results from one source never mix with another.

## Reproducibility

- **Release.** The version reported in the thesis is tagged
  [`v1.0.1-thesis`](https://github.com/shweta-rai11/ArthOMix-app/releases/tag/v1.0.1-thesis) (commit `7a5600f`).
  [`v1.0.2-thesis`](https://github.com/shweta-rai11/ArthOMix-app/releases/tag/v1.0.2-thesis) has the same analysis code and adds the
  [software manual](ArthOMix/docs/SOFTWARE_MANUAL.md) and the updated documentation.
- **Environment.** `renv.lock` pins every R package; the Dockerfile builds the same environment.
- **Precomputed results.** All 140 bundled result files are traced to the analysis run that produced them,
  with SHA-256 checksums ([`ArthOMix/reproduce/provenance/`](ArthOMix/reproduce/provenance/)).
- **Case studies.** The four case studies of the thesis can be repeated in the interface or by script
  ([`ArthOMix/reproduce/case_studies/`](ArthOMix/reproduce/case_studies/)).

Details, including the known limitations, are in [REPRODUCIBILITY.md](REPRODUCIBILITY.md).

## Testing

```sh
cd ArthOMix
Rscript -e 'testthat::test_dir("tests/testthat")'
```

The suite has function-level tests on synthetic data with planted effects, module tests of the Shiny server
logic, and end-to-end tests that drive the interface. It runs on every push through
[`.github/workflows/r-tests.yml`](.github/workflows/r-tests.yml); commits that change only documentation are skipped.

## Repository layout

| Path | Contents |
|---|---|
| `ArthOMix/` | The application: `global.R`, `ui.R`, `server.R`, modules in `R/`, data in `data/`, tests in `tests/` |
| `ArthOMix/docs/` | User guide, software manual, sub-module reference and case-study write-up |
| `ArthOMix/reproduce/` | Provenance records, the original analysis pipelines, and the case-study scripts |
| `deploy/` | Notes on running a private remote instance |
| `.github/workflows/` | Continuous integration: tests, Docker image and deployment base image |

## Citation

If you use ArthOMix, please cite the thesis:

> Rai, S. (2026). *Sex-stratified potential biomarker identification in rheumatoid arthritis* (Doctoral
> thesis). University of Lethbridge, Lethbridge, Alberta, Canada. Software: ArthOMix, release v1.0.1-thesis,
> https://github.com/shweta-rai11/ArthOMix-app

## Contributing

Bug reports and suggestions are welcome through
[GitHub issues](https://github.com/shweta-rai11/ArthOMix-app/issues). Please open an issue to discuss a
larger change before submitting a pull request.

## License

ArthOMix is released under the [MIT License](LICENSE).
