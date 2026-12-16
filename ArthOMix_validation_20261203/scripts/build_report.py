#!/usr/bin/env python3
"""Build D1 (validation report, Markdown -> DOCX via pandoc)."""
import os, sys, subprocess, csv
sys.path.insert(0, os.path.dirname(__file__))
import qa_bugs, qa_features, qa_tables
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "deliverables")
EXTRA = os.path.join(os.path.dirname(__file__), "report_extra.md")   # optional late additions (section 10b etc.)

def esc(x): return str(x).replace("|", "/").replace("\n", " ")
def table(header, rows, cols=None):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join(["---"] * len(header)) + "|"]
    for r in rows:
        r = [r[i] for i in cols] if cols else r
        out.append("| " + " | ".join(esc(c) for c in r) + " |")
    return "\n".join(out) + "\n"

feats = qa_features.FEATURES + qa_tables.FEATURES_MO
order = {"CRITICAL": 0, "HIGH": 1, "MEDIUM": 2, "LOW": 3}
bugs = sorted(qa_bugs.BUGS, key=lambda b: (order[b[1]], b[0]))
def grp(pred): return [f for f in feats if pred(f[4])]
works = grp(lambda s: s == "PASS")
issues = grp(lambda s: s.startswith("PASS (with") or s.startswith("PASS (software"))
partial = grp(lambda s: s.startswith("PARTIAL"))
fails = grp(lambda s: s.startswith("FAIL"))
nott = grp(lambda s: s.startswith("NOT TESTED"))
shots = list(csv.DictReader(open(os.path.join(ROOT, "screenshots", "screenshot_index.csv"))))
def img(sid, cap):
    f = [s["file"] for s in shots if s["screenshot_id"] == sid]
    return f"\n![{sid}: {cap}](../screenshots/{f[0]}){{ width=6in }}\n" if f else ""
extra = open(EXTRA).read() if os.path.exists(EXTRA) else ""

md = f"""---
title: "ArthOMix v1.0.0 - Independent application testing and scientific validation report"
subtitle: "Live site https://www.arthomix.com/ - evaluation-only run of 3 December 2026"
---

**Scope note.** This report describes what was executed on the live application on 3 December 2026 between 12:41 and 16:54 local time, through Chrome, without changing the application. Statements about correctness are limited to the tests listed. Nothing in this report is a claim that any biomarker is biologically validated. {len(nott)} of {len(feats)} inventoried features were not executed (listed in section 6.5).

# 1. Executive summary

ArthOMix is a public R Shiny application (v1.0.0) with four analysis modules (Transcriptomics, Methylomics, Cross-Omics, Multi-Omics; 40 sub-modules), a home guide and a chat assistant. {len(feats)} features were inventoried; {len(feats) - len(nott)} were executed on the live site.

**What works.** The core statistics are implemented correctly. Fourteen independent re-computations in R reproduced the application's numbers exactly or almost exactly: limma differential expression (pooled, female, male; 15,763 genes, differences < 1e-11), the sex-interaction model, candidate-gene overlaps and hypergeometric p-values, GO enrichment p-values, Mendelian-randomisation IVW estimates (expression and methylation), single-gene AUC and confusion matrices, limma on M-values for methylation (three models), SVA + bacon, the methylation sex-interaction model, a Fisher overlap test, EpiDISH cell fractions (r = 0.9998), the Cross-Omics Stouffer aggregation, SNF clustering (27 of 27 samples identical) and DIABLO error rates (0.179 offline vs 0.175). Null and negative results are generally shown honestly (external validation failures, null MR, non-associated WGCNA modules, colocalisation disagreement).

**What does not.** {sum(1 for b in bugs if b[1]=='CRITICAL')} critical, {sum(1 for b in bugs if b[1]=='HIGH')} high, {sum(1 for b in bugs if b[1]=='MEDIUM')} medium and {sum(1 for b in bugs if b[1]=='LOW')} low issues were registered. The most important are:

1. **Leakage in the preloaded Multi-Omics cells (B-019).** The live DIABLO panel reports AUROC 0.962 for anti-TNF response in 27 patients, single-omics models report 0.995 and 1.000, and SNF "unsupervised" clusters separate responders perfectly. All 150 input features were selected with the outcome on the full sample (every feature has p < 0.01). The project's own nested estimate for the same cell is AUROC 0.404.
2. **Availability.** The tester's session was lost six times in about four hours, and during every Multi-Omics background job outside requests to the site timed out for 8-16 minutes. Of seven such jobs, two returned a result, one returned an error (MOFA) and four ended in a site restart with no result (Biomarker Discovery, SNF Clustering, DIABLO on uploaded data, and the page load after MOFA). **(B-008, B-016, B-021, B-023, B-024, B-027, B-028)**
3. **Anti-conservative methylation statistics (B-015).** With randomly permuted labels the SVA + bacon pipeline reported 13 significant CpGs (9 with real labels); 14 of 20 offline permutations produced at least one "significant" CpG.
4. **Broken or unavailable functions on the server:** BMIQ normalisation returns 25% missing values (B-009), Feature Selection CSV download (B-001), Immune Deconvolution (B-003), Methylomics SVM (B-013), MOFA (B-022), Multi-Omics Pathways from the preloaded panel (B-025).
5. **Panel-level significance shown as significance (B-026).** The Multi-Omics Gene-CpG table and Biomarker Card report expression FDR 5e-04 and "Significant: Yes" for a gene whose genome-wide FDR in the same export is 0.99.
6. **Cross-Omics gene-level methylation calls (B-018)** rest on a combination test that the screen describes as a mean; 17 of 17 "integrated" genes had no significant CpG.

**Overall.** ArthOMix is a broad and largely numerically correct analysis front-end, but it is not yet reliable as a scientific research application: several displayed performance figures are optimistic for reasons a user cannot see, the public deployment is unstable, and nine functions could not produce a valid result on the server. The descriptive findings of the reference paper (Tao et al. 2021) reproduce on the public data, but its reported prediction accuracy is reproduced only when features are selected before cross-validation, and falls to 42% under nested validation (section 13).

# 2. Application overview

| Item | Observation |
|---|---|
| URL / access | https://www.arthomix.com/ ; no login required; hosted on a Hugging Face Space (503 page text during outage) |
| Version | ArthOMix v1.0.0 (footer); server reports R 4.4.2, limma 3.62.2 in the DE record |
| Modules | Home, Modules, Transcriptomics (15 sub-modules), Methylomics (14), Cross-Omics (3), Multi-Omics (8), ArthOChat |
| Data sources | Bundled ("preloaded") cohorts, CSV/RDS upload, fetch from NCBI GEO |
| Bundled data | Merged whole-blood expression cohort (GSE93272 + GSE110169, n = 183), external GSE15573, synovium GSE89408, whole-blood methylation cohort (2.1 GB), external GSE111942, RA anti-TNF multi-omics cohort (GSE138747), eQTL/mQTL and GWAS summary statistics |
| Session model | One R session per browser tab; no save/restore; every reload or disconnect loses all state |

{img('S001', 'Landing page')}

# 3. Complete feature inventory

The full inventory, with every crawled input, button, download and output (1,766 controls), is in `D2_feature_inventory.xlsx`. Status per feature:

{table(["Module", "Feature", "Status", "Tests", "Bugs"], feats, [0, 1, 4, 5, 7])}

# 4. Testing methodology

* **Interface testing.** Every action was performed on the live site in Chrome. An in-page helper script read inputs, outputs, notifications and errors and fetched download links; it did not alter the application. Screenshots were taken at key points (`screenshots/`, index in `screenshot_index.csv`).
* **Parameters.** Defaults were used unless stated; the exact parameters of each experiment are in `D3_dataset_testing_results.xlsx` (sheet Experiments) and in the chronological log `logs/testing_log.md` (test IDs T000-T144).
* **Independent verification.** Downloaded results were recomputed in a local R installation with scripts kept in `scripts/` (verification IDs V010-V141). Where the bundled input was needed, the local copy of the same file was read (read-only).
* **Negative controls.** Label permutation within sex for methylation (in the app and 20 times offline); within-dataset permutation for expression (offline).
* **Input handling.** Ten deliberately valid or malformed expression uploads (U1-U10) and three methylation uploads.
* **Limits.** Evaluation only: no source, data or configuration was changed. Six session losses and two losses of the browser-automation connection interrupted the run; testing resumed each time from the last completed test. After the fourth loss testing was paused; the owner then asked for the remaining Multi-Omics parts to be finished on the live site, which was done until 16:54, when further background jobs were judged pointless (four consecutive failures). After the first outage the 2.1 GB preloaded methylation load was not repeated on purpose.

# 5. Dataset inventory

{table(["Accession", "Title", "Type", "n", "How loaded", "Compatibility", "Outcome"], qa_tables.DATASETS, [0, 1, 2, 4, 6, 7, 9])}

Of the seven prioritised series, one was analysed in depth (GSE93272), two through the preloaded multi-omics cohort (GSE138746, GSE138747), one was fetched but is too small to analyse (GSE7524), two could not be fetched by the app (GSE11083, GSE148537; the latter is a 4-sample breast-cancer cell-line series and is not a suitable RA dataset) and one was not reached (GSE93776).

# 6. Feature-by-feature testing results

## 6.1 Features that work ({len(works)})

{table(["Module", "Feature", "Tests", "Remarks"], works, [0, 1, 5, 8])}

## 6.2 Features that work with defects or concerns ({len(issues)})

{table(["Module", "Feature", "Status", "Bugs", "Remarks"], issues, [0, 1, 4, 7, 8])}

## 6.3 Features that partially work ({len(partial)})

{table(["Module", "Feature", "Tests", "Remarks"], partial, [0, 1, 5, 8])}

## 6.4 Features that fail ({len(fails)})

{table(["Module", "Feature", "Bugs", "Remarks"], fails, [0, 1, 7, 8])}

## 6.5 Features not tested ({len(nott)})

{table(["Module", "Feature", "Reason"], nott, [0, 1, 8])}

Also not executed inside otherwise tested features: DESeq2 and limma::treat paths, Preprocessing/Merge on a raw upload (U7), Methylomics GEO fetch, upload paths of the two Cross-Omics convergence sub-modules, the Multi-Omics Sex-Stratified run, a second attempt at Biomarker Discovery, SNF/Compare on uploaded data, Multi-Omics 'Retrieve from GEO', guide steps 4-8, and repeat runs of stochastic modules in a fresh session.

## 6.6 Results produced but not independently verified

WGCNA modules (both omics), feature-selection panels, classifier training/CV/test AUCs other than the hand-checked metric arithmetic, nested-CV estimates, colocalisation, cross-tissue and cross-ancestry replication, Cross-Omics convergence tables, DMRcate regions (only checked by permutation), and all bundled ("precomputed") tables.

# 7. Detailed results from each dataset

{table(["Test", "Dataset", "Module", "Parameters", "Result", "Verification", "Classification"], qa_tables.EXPERIMENTS)}

{img('S011', 'Differential expression, pooled (T010)')}

# 8. Biomarker discovery results

All lists are application outputs kept in `biomarkers/`; none is a validated biomarker.

**Transcriptomics (bundled whole-blood cohort).** Consensus panels from LASSO, random forest and SVM-RFE on a 70% training split: female CCR5, LTK, HMGB2, MS4A3, MS4A4A; male MS4A3, HMGB2, B3GNT2; pooled MS4A4A, FCGBP, ABCA1, CCR5, LTK, ST6GALNAC3, C5orf30, WBP4. Candidate sets before selection: 71 (female), 345 (male), 357 (union). In synovium (GSE89408) two of four female-panel genes replicated (MS4A4A, HMGB2) and CCR5 reversed direction. HMGB2 single-gene AUC 0.879 (0.831-0.927) on the full cohort.

**Methylomics (GSE71841 upload, 12 RA / 12 HC).** Plain limma: no significant CpG. SVA + bacon: 9 CpGs (cg00540941 HLA-DOA, cg07451641 SRGAP3, cg05696877 IFI44L, cg16320888, cg26336265, cg15654485 HLA-DRB6, cg07376282 GPR37, cg00440797 HLA-DRB5, cg14075454 HLA-DRB1) - not distinguishable from the permutation null (B-015). 42-44 DMRs, dominated by polymorphic HLA and known genetically driven loci. 113 candidate CpGs; 38-CpG "consensus" panel from random-forest methods only.

**Methylomics (preloaded female cohort).** 12-CpG panel; internal test AUC 0.60-0.69; external GSE111942 AUC 0.17-0.70.

**Cross-Omics (example tables).** No integrated gene at default thresholds; 17 at relaxed thresholds, none supported by a significant CpG (B-018).

**Multi-Omics (preloaded Female-Adalimumab cell).** DIABLO selected 20 genes and 20 CpGs on one component (`T140_mo_diablo_selected_features.csv`); see section 10 for why this list is not interpretable.

# 9. Sex-specific analysis results

| Analysis | Female | Male | Pooled | Comment |
|---|---|---|---|---|
| Tx DE, significant genes (adj.P < 0.05, abs log2FC >= 0.5) | 163 (86 RA / 59 HC) | 1,225 (17 RA / 21 HC) | 321 (103 / 80) | Reproduced exactly. The male stratum yields 7.5 times more DEGs with a quarter of the samples; the input is ComBat-corrected with group protected and unbalanced batch-by-group cells, a setting known to exaggerate group differences. Treat the male list with caution. |
| Tx sex interaction | - | - | 802 genes | Reproduced exactly; 270 if array weights are used as in the DE tab. |
| Tx internal test AUC (LR) | 0.812 (0.674-0.950) | 0.900 (0.700-1.000), n = 11 | 0.953 (0.901-1.000) | |
| Tx nested-CV AUC | 0.826 (0.748-0.903) | 0.922 (0.820-1.000) | 0.882 (0.833-0.931) | |
| Tx external GSE15573 AUC (LR) | 0.729 (0.522-0.935), n = 24 | 0.550 (0.175-0.900), n = 9 | 0.819 (0.670-0.967) | Male training/CV AUC of 1.000 does not replicate. |
| Mx DMP (limma), GSE71841 | 0 significant (9 vs 9) | not run (3 vs 3) | 0 | Underpowered warning shown. |
| Mx sex interaction | - | - | 3 CpGs | Reproduced; top hit driven by 3 male RA samples. |
| Mx MR (preloaded) | 6 CpGs, all null | not run | - | |
| Cx Biomarker Convergence (preloaded) | 43 genes; 30 with both eQTL- and mQTL-MR support, 14 of them in the MHC | not run | - | |

The application treats sex as a first-class design factor (stratified, interaction and pooled strategies; small-stratum warnings; blocked designs when a cell is empty). The weakness is statistical power in male strata, which the app flags but still reports as point estimates such as AUC 1.000.

# 10. Multi-omics integration results

Preloaded "RA anti-TNF Multi-Omics Dataset", cell "Female - Adalimumab (response)": 27 patients (13 non-responders, 14 responders), 50 genes and 100 CpGs.

| Analysis | Parameters | Result on the live site | Independent check |
|---|---|---|---|
| DIABLO | ncomp tuned (1 chosen), keepX 20 / 20, design 0.1, 5-fold x 10, seed 1 | BER 0.175; AUROC 0.962 (0.897-1.000) | BER 0.179 offline |
| Single-omics elastic-net | same samples | Transcriptomics 0.995; Methylomics 1.000 | - |
| SNF | K 10, alpha 0.5, T 20, 2 clusters | 14 / 13; cluster x response 0/14 and 13/0; Fisher p 5e-08 | identical clusters offline |
| MOFA | defaults | fails: mofapy2 not installed | - |
| Biomarker Discovery | as DIABLO, plus 20% sealed hold-out | no result: session disconnected after about 8 minutes (B-024) | - |
| SNF Clustering | K 10, alpha 0.5, T 20, 2 clusters | no result: site restart after 13.5 minutes (B-027) | - |

**These results are not evidence of predictability.** A Welch t-test of each input feature against the outcome on all 27 samples gives p < 0.01 for 50 of 50 genes and 100 of 100 CpGs (largest p 0.009). The features were therefore chosen with the outcome before cross-validation; any classifier or clustering run on them will separate the classes. The deployment's own nested table for this cell reports AUROC 0.404 (0.215-0.592). The screen labels the 0.962 figure "pooled out-of-fold predictions, per-fold refits" and shows no warning.

Each job took about 14 minutes on the server (4 seconds offline) and blocked the site for other users (B-020, B-021).

**Other Multi-Omics sub-modules.** SNF Clustering (preloaded cell): setup works, the run ended in a site restart (B-027). Gene-CpG Mapping (preloaded Etanercept panel): 723 gene-CpG pairs from 21 genes and 613 CpGs; 0 significant pairs; every pair classified "Weak/uncertain" - an honest null, but the table's expression FDR is computed over the 21 panel genes only (0.0002-0.011 versus genome-wide 0.99-1.00) and the column called delta beta holds M-value differences (B-026). Pathways: cannot run from the preloaded panel (B-025). Biomarker Card: renders (SV2B - cg14167651) and inherits the B-026 problem.

**Uploaded data (GSE138746 counts + GSE138653 betas, 79 patients).** Upload, orientation detection, validation, sample matching (79/79), variance filtering, activation and cohort harmonisation all worked. The DIABLO run on this dataset (3-class response) never returned on the live site (B-028). The same analysis offline, with outcome-blind features, gives a balanced error rate of 0.65-0.70, i.e. chance for three classes (V156).
{extra}

# 11. Machine-learning performance

| Model set | Train AUC | CV AUC | Internal test AUC | Nested-CV AUC | External AUC |
|---|---|---|---|---|---|
| Tx female, 5 genes, LR | 0.971 | 0.956 | 0.812 (0.674-0.950) | 0.826 (0.748-0.903) | 0.729 (0.522-0.935) |
| Tx male, 3 genes, LR | 1.000 | 1.000 | 0.900 (0.700-1.000) | 0.922 (0.820-1.000) | 0.550 (0.175-0.900) |
| Tx pooled, 8 genes, LR | 0.953 | 0.921 | 0.953 (0.901-1.000) | 0.882 (0.833-0.931) | 0.819 (0.670-0.967) |
| Mx female, 12 CpGs, LR | 0.754 | 0.746 | 0.604 | 0.708 (0.662-0.753) | 0.196 (0.055-0.337) |
| Mx female, 12 CpGs, RF | 1.000 | 0.783 | 0.670 | - | 0.667 (0.491-0.842) |
| Mx female, 12 CpGs, XGBoost | 0.898 | 0.753 | 0.685 | - | 0.563 (0.392-0.735) |
| Mx female, 12 CpGs, kNN | 0.832 | 0.798 | 0.680 | - | 0.702 (0.545-0.860) |
| Mo Female-Adalimumab, DIABLO | - | 0.962 (leaked) | - | 0.404 (deployment table) | - |

Leakage assessment. Transcriptomics: feature selection uses the 70% training split and the app additionally offers a nested ("leakage-safe") estimate, which is the figure to quote; however, the candidate genes fed into selection come from DE and WGCNA run on all samples, so the simple internal-test AUC is optimistic, as the app itself states. Methylomics: the app shows a "Not leakage-safe ... exploratory" banner; the automatic wording understates the train-test gap (B-012); external validation fails. Multi-Omics: leaked (B-019). Metric arithmetic (sensitivity, specificity, PPV, NPV, F1, MCC) was hand-checked and is correct.

# 12. Drug-response analysis

The only drug-response function is the Multi-Omics module on the preloaded anti-TNF cohort (responder vs non-responder to adalimumab or etanercept, by sex). The executed cell is described in section 10; its live results are invalid because of feature pre-selection. The Biomarker Discovery run on the same cell did not complete (B-024). The full PBMC cohort (79 patients, both drugs, three response classes) was uploaded successfully, but the live DIABLO run on it did not return (B-028); offline the same analysis shows no response signal (balanced error 0.65-0.70, chance 0.667; V156). A per-drug, two-class random forest that mirrors the published design gives 42% accuracy under nested validation (V157; section 13). There is no drug-response function in the Transcriptomics or Methylomics modules beyond using response as the group column.

# 13. Comparison with the published paper

The owner confirmed the reference paper as Tao et al., Arthritis Rheumatol 2021;73:212-222 (https://doi.org/10.1002/art.41516). Its full text was retrieved from PubMed Central; the supplement was not available. Detail in `D4_scientific_validation_comparison.xlsx`.

Because the live application could not complete a run on the full cohort (B-028), the comparison rests partly on an offline reanalysis of the same files that were uploaded to the app (V157, `scripts/verify_tao2021_like_for_like.R`). Three results matter:

1. **The descriptive findings of the paper reproduce.** Cohort composition, the number of nominal DEGs per drug (556 and 452 here; 549 and 460 published), the small overlap between drugs (1.3% here; 2% published) and six of seven named genes agree.
2. **Nothing is significant after correction**, as the paper itself states. The nominal gene lists are smaller than the number expected by chance.
3. **The published accuracy is reproduced only when features are selected before cross-validation** (89% and 84% here; 85.9% and up to 79% published). With selection repeated inside each training fold, accuracy is 42% for both drugs, below the majority-class rate. This is the same mechanism as B-019 in the app's preloaded Multi-Omics cells. The paper's main text does not state which design it used, so this report makes no statement about the paper's procedure.

The consequence for ArthOMix: the preloaded Multi-Omics panels agree with the publication for the reason given in point 3, and the application's own nested figures (AUROC 0.30-0.67) are the ones that the public data support.

{table(["ID", "Published finding", "ArthOMix in this run", "Classification", "Comment"], qa_tables.COMPARISON)}

# 14. Independent statistical verification

| ID | Quantity | Outcome |
|---|---|---|
| V010-V012 | limma DE with array weights: logFC, t, p, adj.P for 15,763 genes; pooled, female, male | Exact (< 1e-11); counts identical |
| V011/V012 | Within-dataset label permutation of the expression matrix (20x) | 0 genes at adj.P < 0.05: test calibrated |
| V013 | Sex-interaction model | Exact; depends on absence of array weights (802 vs 270) |
| V030 | Candidate sets and hypergeometric p | Exact |
| V051 | Classification metrics from confusion counts | Exact |
| V060, V116 | MR IVW estimate, SE, p | Exact |
| V064 | GO enrichment hypergeometric p | Exact |
| V068 | Single-gene AUC and confusion matrix | Exact |
| V103-V106 | limma on M-values (3 models), SVA + limma, bacon | Exact (< 4e-14); bacon inflation/bias identical |
| V109 | Methylation sex interaction | Exact |
| V112 | Module-DMR Fisher test | Exact |
| V119 | EpiDISH CP cell fractions | r = 0.9998, max difference 0.032 (partial) |
| V121 | Permutation null of SVA + bacon (20x) | 14 of 20 with >= 1 significant CpG: **anti-conservative** |
| V130 | Cross-Omics counts and Stouffer gene-level p | Reproduced; method differs from on-screen description |
| V140 | Outcome association of the preloaded multi-omics features | 150 of 150 p < 0.01: **pre-selected with the outcome** |
| V140b | DIABLO error rate | 0.179 vs 0.175 (fold randomisation) |
| V141 | SNF cluster membership | Identical, 27 of 27 |
| V150 | Gene-CpG Mapping export vs screen and card | Card values traced to the export; panel-level vs genome-wide FDR discrepancy; dbeta column = delta-M |
| V156 | DIABLO on the uploaded 79-patient data (offline only) | Balanced error 0.65-0.70 = chance; no live result to compare |
| V157 | Published per-drug random-forest design on the uploaded data (offline only) | DEG counts and overlap match the paper; accuracy 84-89% with selection outside CV, 42% nested |

Multiple-testing correction (BH) was recomputed from application p-values and matches. No formula error was found in any reproduced computation; the problems are in what is fed to correct formulas (B-019), in the choice of procedure (B-015, B-018) and in software/deployment defects.

# 15. Software bugs and errors

Full register with steps, evidence and fixes: `D5_bug_register.xlsx` (also CSV).

{table(["ID", "Severity", "Category", "Module", "Title"], bugs, [0, 1, 2, 3, 4])}

{img('S037', 'Immune deconvolution error (B-003)')}
{img('S055', 'Normalization comparison; BMIQ output contains 24.8% missing values (B-009)')}
{img('S056', 'Site-wide disconnect during Cell-Type export (B-016)')}
{img('S061', 'Guided workflow, step 3 of 8 (T147)')}
{img('S065', 'Pathways: candidate data not ready, Run gives no response (B-025)')}
{img('S066', 'Multi-Omics Biomarker Card (T152)')}

# 16. User-interface evaluation

Strengths: clear module/sub-module navigation with status badges (DONE/STALE); parameters visible next to results; "Actual parameters used" blocks; reproducibility tables, record JSON with package versions and R snippets; many limitation notes written in plain language; consistent download buttons; good upload messages for non-numeric and transposed files.

Weaknesses: many run buttons need a second click (B-002); long operations give no progress and cannot be cancelled; the busy state of one job blocks every other tab of the session despite the "stays usable" text; no session save, so a reload or outage loses everything; first opening of each sub-module shows "Loading..." for about 4 seconds; unrounded numbers and internal object names in user text; some silent buttons (no output, no message); sub-modules must be added one by one before use; mobile and small-window layout was not tested.

# 17. Reproducibility assessment

* Same-session repeat: the SVA + bacon DMP run repeated with identical settings gave byte-identical p-values (T103b).
* Seeds: exposed for feature selection, classifiers, WGCNA, SNF and DIABLO.
* Offline reproduction from the same inputs: exact for all deterministic statistics (section 14); DIABLO differs only by fold randomisation.
* Download vs display: downloaded tables matched displayed counts in every checked case (DE, DMP, DMR, Cross-Omics); exception B-017 (flag vs FDR) and the broken download B-001.
* Not done: repeat of stochastic modules in a fresh session; deployment reproducibility (the server lacks kernlab and mofapy2, so the public instance does not match the code base).

# 18. Scientific strengths

1. Standard, well-chosen methods (limma, DMRcate, WGCNA, EpiDISH, TwoSampleMR-style IVW, coloc, mixOmics, SNFtool) implemented faithfully.
2. Sex is handled explicitly throughout, with design feasibility checks.
3. Honest reporting of nulls and failures in many places: external validation, MR without MHC, coloc vs MR disagreement, "not leakage-safe" banners, nested-CV estimates beside naive ones, post-hoc labels on SNF outcome tables.
4. Evidence triangulation (expression, methylation, QTL-MR, cross-tissue, cross-ancestry).
5. Per-run provenance records.

# 19. Scientific limitations

1. Preloaded Multi-Omics cells are restricted to outcome-selected features; every live result on them is circular (B-019).
2. SVA + bacon and raw-p-seeded DMRs create findings under the null in small studies (B-015).
3. Cross-Omics gene-level methylation significance is not supported by CpG-level evidence and is mis-described (B-018).
4. The default pooled expression model ignores sex and study; the merged matrix is batch-corrected with the group protected; male-stratum results are unstable (n = 38, external AUC 0.55).
5. "Consensus" feature panels can arise from two correlated selectors.
6. Biomarker Cards mix strata and precomputed/live evidence without labels.
7. In the Multi-Omics Gene-CpG table and card, significance is assessed over pre-selected panel genes rather than genome-wide (B-026).
8. Many displayed tables are precomputed offline and cannot be regenerated or checked from the interface.
9. Methylation classifiers do not generalise to the external cohort (AUC 0.17-0.70).
10. Small-sample outputs (male panels, 12-vs-12 methylation) are presented with the same visual weight as well-powered ones.

# 20. Recommended improvements

{table(["Priority", "Area", "Recommendation", "Bugs"], qa_tables.RECS)}

# 21. Overall application assessment

| Dimension | Assessment |
|---|---|
| Numerical correctness of implemented statistics | High - every reproduced computation matched |
| Validity of displayed performance figures | Mixed - Transcriptomics acceptable when the nested estimate is used; Methylomics weak and honestly flagged; Multi-Omics preloaded results invalid |
| Statistical calibration | Good for limma paths; poor for SVA + bacon on small samples and for Cross-Omics gene-level calls |
| Completeness on the live server | 9 functions could not produce a valid result (Immune Deconvolution, BMIQ, Methylomics SVM, MOFA, Pathways, Biomarker Discovery run, SNF Clustering run, DIABLO on uploaded data, FS download); {len(nott)} features untested |
| Stability | Poor - six session losses and repeated 8-16-minute site-wide blocks in about four hours; four of seven Multi-Omics background jobs ended in a site restart |
| Transparency | Good - parameters, limitations and provenance are mostly shown; gaps where precomputed and live evidence are mixed |
| Readiness as a scientifically reliable research application | **Not yet.** Suitable for exploratory use by an informed analyst who checks each figure; not suitable for presenting biomarker or drug-response performance without the fixes in section 20 (priorities 1-6) and a re-test |

Files: `deliverables/` (this report, D2-D5, D8), `biomarkers/` (D6), `screenshots/` (D7), `raw_outputs/`, `scripts/`, `test_inputs/`, `logs/testing_log.md`.
"""
p = os.path.join(OUT, "D1_ArthOMix_validation_report.md")
open(p, "w").write(md)
subprocess.run(["pandoc", p, "-o", os.path.join(OUT, "D1_ArthOMix_validation_report.docx"), "--resource-path", OUT, "--toc", "--toc-depth=2"], check=True, cwd=OUT)
print("report written", len(md.split()), "words")
