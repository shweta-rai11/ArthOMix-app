#!/usr/bin/env python3.11
"""Green (008000) corrections for the final-submission checklist. Usage: phase5.py rev/word/document.xml"""
import re, sys
DOC = sys.argv[1]
src = open('/Users/swetarai/ArthOMix/ArthOMix/reproduce/paper_checks/edit_doc.py', encoding='utf8').read()
src = src.split("# ---------------------------------------------------------------- 1.")[0]
src = src.replace('DOC = sys.argv[1] if len(sys.argv) > 1 else "rev/word/document.xml"', f'DOC = "{DOC}"').replace('BLUE = "0000FF"', 'BLUE = "008000"')
exec(compile(src, "helpers", "exec"))

# quotes are stored as &quot; in this document.xml: make the text layer see them as plain "
def unesc(s):
    return s.replace("&lt;", "<").replace("&gt;", ">").replace("&quot;", '"').replace("&apos;", "'").replace("&amp;", "&")

def para_by_index(i):
    return list(P_RE.finditer(xml))[i]

def replace_in_para_idx(i, old, new):
    """Same as replace_in_para but addressed by paragraph index (for headings/TOC with non-unique text)."""
    global xml
    pm = para_by_index(i)
    p = pm.group(0)
    runs = split_runs(p)
    full = "".join((t or "") for (_, _, _, t) in runs)
    if full.count(old) != 1:
        raise SystemExit(f"[{i}] '{old[:50]}' found {full.count(old)}x in: {full[:80]}")
    start = full.find(old); end = start + len(old); off = 0; pieces = []
    for k, (s, e, rpr, t) in enumerate(runs):
        if t is None: continue
        rs, re_ = off, off + len(t); off = re_
        if re_ <= start or rs >= end: continue
        pieces.append((k, max(start, rs) - rs, min(end, re_) - rs))
    first_rpr = runs[pieces[0][0]][2]; newp = p
    for j, (k, ls, le) in reversed(list(enumerate(pieces))):
        s, e, rpr, t = runs[k]; parts = []
        if t[:ls]: parts.append(mk_run(rpr, t[:ls]))
        if j == 0 and new: parts.append(mk_run(blue_rpr(first_rpr), new))
        if t[le:]: parts.append(mk_run(rpr, t[le:]))
        newp = newp[:s] + "".join(parts) + newp[e:]
    xml = xml[:pm.start()] + newp + xml[pm.end():]
    log.append(f"replace in para {i}: '{old[:50]}' -> '{new[:50]}'")

def heading(old_text, new_text):
    """Rename a heading whose full text equals old_text, and the matching TOC entry if present."""
    idx = [i for i, m in enumerate(P_RE.finditer(xml)) if para_text(m.group(0)).strip() == old_text and 'Heading' in (re.search(r'<w:pStyle w:val="([^"]+)"', m.group(0)) or [None, ''])[1]]
    if len(idx) != 1:
        raise SystemExit(f"heading '{old_text}' matched {len(idx)}")
    replace_in_para_idx(idx[0], old_text, new_text)
    toc = [i for i, m in enumerate(P_RE.finditer(xml)) if i < 53 and re.fullmatch(re.escape(old_text) + r"[\s\d]*", para_text(m.group(0)).strip())]
    for i in toc:
        replace_in_para_idx(i, old_text, new_text)

def delete_empty_paras(indices):
    global xml
    ps = list(P_RE.finditer(xml))
    for i in sorted(indices, reverse=True):
        p = ps[i].group(0)
        assert para_text(p).strip() == "" and "<w:drawing" not in p and "sectPr" not in p, f"para {i} not empty"
        xml = xml[:ps[i].start()] + xml[ps[i].end():]
        log.append(f"deleted empty paragraph {i}")

def resize(rid, w_in, h_in):
    global xml
    ps = list(P_RE.finditer(xml))
    hits = [m for m in ps if f'r:embed="{rid}"' in m.group(0)]
    assert len(hits) == 1, rid
    p = hits[0].group(0); cx, cy = int(w_in * 914400), int(h_in * 914400)
    q = re.sub(r'<wp:extent cx="\d+" cy="\d+"/>', f'<wp:extent cx="{cx}" cy="{cy}"/>', p)
    q = re.sub(r'<a:ext cx="\d+" cy="\d+"/>', f'<a:ext cx="{cx}" cy="{cy}"/>', q)
    xml = xml[:hits[0].start()] + q + xml[hits[0].end():]
    log.append(f"resized {rid} -> {w_in}x{h_in} in")

R = replace_in_para
# ---- scientific claims: leakage safeguards / test language
R("The central achievement of this chapter is", "automated tests of statistical contracts, provenance records", "automated tests that evaluate selected statistical contracts, provenance records")
R("ArthOMix is a web application built with the Shiny package", "validation and provenance enter it", "validation and provenance enter it.")
R("The application was developed to address the problem of producing overly optimistic results",
  "an integration test verifies that the classifier's test set is exactly that hold-out (see Software testing).",
  "an integration test checks that the classifier's test set is exactly that hold-out; this check passed in the latest full run (see Software testing).")
R("The application was developed to address the problem of producing overly optimistic results",
  "and the classifier sub-modules compute the AUC with a fixed direction, so that a classifier below chance is not reported as above chance;",
  "and the Diagnostic Model and Diagnostic Classifier sub-modules compute the AUC with a fixed direction, so that a classifier below chance is not reported as above chance (the Validation tab of the Methylomics Feature Selection sub-module still uses the automatic direction, a defect recorded under Software testing);")
R("ArthOMix provides a complete framework for the rigorous discovery",
  "ArthOMix provides a complete framework for the rigorous discovery and evaluation of candidate biomarkers",
  "ArthOMix provides a framework for the discovery and leakage-conscious evaluation of candidate biomarkers")
R("The analysis is broadly organised in three layers", "Server-wide tests", "Server-level tests")
R("The analysis is broadly organised in three layers", "and verify that each renders without an output error", "and check that each renders without an output error")
# ---- sex-specific: stratification vs interaction
R("Small, heterogeneous case-study cohorts.", "cannot distinguish absence of a sex-specific signal from lack of power",
  "cannot distinguish the absence of a sex-dependent signal, whether sought by stratification or by the interaction test, from lack of power")
R("Sex is modelled as a sex-agnostic binary metadata label", "Sex is modelled as a sex-agnostic binary metadata label with sex-agnostic genetic evidence.",
  "Sex is modelled as a binary metadata label, and the genetic evidence is sex-agnostic.")
R("Compared with the Shiny applications reviewed in the Introduction", "and feature selection, classifiers, and biomarker reports are produced per sex.",
  "and feature selection, classifiers, and biomarker reports are produced per sex (a stratified comparison, which by itself does not test a sex-by-disease interaction).")
R("A cross-layer biomarker panel is identified using a repeated cross-validation framework",
  "This process is conducted on the entire cohort and separately by sex to determine whether the identified panel varies between male and female patients.",
  "This process is conducted on the entire cohort and separately by sex, so that the panels selected in women and men can be compared descriptively; the module does not test a sex-by-group interaction.")
# ---- MR causal claims
R("analysis tests whether an eQTL association and a disease association", "with a focus on PP.H4 as evidence for a shared causal variant",
  "with PP.H4 read as support for a shared causal variant under the single-causal-variant assumption, not as proof of causality")
R('Cross-Ancestry MR Replication" module assesses', "A gene is considered a relevant biomarker only if it appears in additional, independent data.",
  "A gene is treated as replicated only if its MR estimate is also supported in independent data; this is genetic replication, not evidence that the gene is a biomarker.")
R("Users can select the significance threshold for each replication arm", "By default, the program uses three built-in datasets", "By default, the module uses three built-in datasets")
# ---- gene-CpG duplication, mechanistic and patient-stratification claims
R("The transcriptomic and methylomic data are usually analysed separately", " For sex-based studies, no published interface combining single-omics and multi-omics analysis has been developed.", "")
R("a combined interface for single-omics and multi-omics analysis has not yet been developed",
  "In terms of sex-aware analysis, a combined interface for single-omics and multi-omics analysis has not yet been developed.",
  "To our knowledge, no published interface combines sex-aware single-omics and multi-omics analysis.")
R("which correlates two independently computed result sets", "to surface coordinated, cross-layer molecular signatures that no single omics layer could reveal alone.",
  "to model coordinated, cross-layer signatures in matched samples; these are statistical associations, not mechanistic links.")
R("In this module, there are nine parts", "The process starts with a Data Workspace stage", "The process starts with the Dataset Workspace")
R("Spectral clustering is then used to divide the fused similarity network into patient subgroups",
  "a single-omics fallback mode enables the same stratification logic to operate on just one omics layer.",
  "a single-omics fallback mode enables the same clustering logic to operate on just one omics layer. The subgroups are data-driven clusters; the stability and association results describe their robustness and their relation to the recorded labels and do not establish clinically distinct patient strata.")
R("A cross-layer biomarker panel is identified using a repeated cross-validation framework",
  "by an interpretation layer (the Biomarker Card, which reads the Gene–CpG Mapping results).", "by the Biomarker Card (described below).")
R("The module uses MOFA2", "through patient stratification with stability assessment", "through unsupervised sample clustering with stability assessment")
R("Within the Methylomics module, the Biomarker Card details a single CpG", "and provides patient-level support for a potential biomarker.", "and summarises the per-sample evidence for a candidate biomarker.")
R("Add additional omics layers.", "across the entire regulatory cascade from methylation to protein", "across several molecular layers, from methylation to protein")
# ---- internal hold-out vs frozen-model external validation
R("Reserve validation samples", "They undergo the same normalisation as the complete dataset, serving as an internal hold-out rather than an independent cohort.",
  "They undergo the same normalisation as the complete dataset, so they serve as an internal hold-out rather than an independent cohort: their result is an internal hold-out estimate in the sense of Table 5.3, not a frozen-model external validation, even though it is displayed on the External Validation tab.")
R("The sub-module comprises four tabs: Model Training", "This external cohort is solely used for validation and is never employed to train or refit any classifier",
  "Only the bundled and uploaded cohorts constitute frozen-model external validation in the sense of Table 5.3; the reserved samples give an internal hold-out estimate. The external cohort is used solely for validation and is never employed to train or refit any classifier")
R("In preloaded mode, classifiers are trained on the bundled cell-type-adjusted", "using a stratified 75/25 split for training and internal testing",
  "using a stratified 75/25 split for training and internal testing (an internal hold-out in the sense of Table 5.3)")
R("The classifiers trained in the Diagnostic Classifier submodule are applied", "are applied to a different cohort using the Shiny-based Methylomics Validation module.",
  "are applied, without refitting, to a different cohort in the Methylomics Validation sub-module (frozen-model external validation, Table 5.3).")
# ---- testing and reproducibility
R("ArthOMix is powered by R 4.4.2.", "restored by the Dockerfile (rocker/r-ver:4.4.2) and the continuous-integration workflow.",
  "restored by the Dockerfile (rocker/r-ver:4.4.2); the repository does not currently include a continuous-integration workflow, so the test suite is run locally.")
R("Testing is done using testthat.", "The four remaining failed blocks are open.",
  "Of the four remaining failed blocks, the two methylation feature-selection failures reflect a live defect: the Validation tab of the Methylomics Feature Selection sub-module (frozen-panel and nested cross-validated AUC) calls pROC without a fixed direction, so a panel that ranks cases below controls is reported with an AUC above 0.5 where the tests expect the true, below-chance value; the Diagnostic Model and Diagnostic Classifier sub-modules fix the direction and are not affected. The two guided-workflow end-to-end failures come from a test script written for an earlier version of the guide: it sets a data-choice input that no longer exists and expects the guide to open at step 2, whereas the current guide opens at step 1 (Choose data) on the Dataset tab, and it expects the sidebar to list the eight workflow steps before the guided workflow has been started. These two blocks therefore test an outdated interface rather than a defect, but the script has not been rewritten and they are reported as failed.")
R("Operating System: Platform-independent", "Platform-independent (tested on macOS and Ubuntu Linux via continuous integration); a Dockerfile is provided.",
  "Platform-independent in principle (developed and tested on macOS); a Dockerfile based on rocker/r-ver:4.4.2 (Ubuntu Linux) is provided but, as noted under Limitations, the Docker image and Windows were not evaluated.")
# ---- case-study text: interface statement, grammar, heading
R("To demonstrate what the application does and does not support",
  "Each analysis uses the application’s own analysis functions with the default settings offered by the interface, from an R script included in the repository. The graphical interface was not used for them, and their reproduction through the browser is listed under limitations (a differential-expression run on the bundled cohort performed through the interface is shown in Figure 5.12).",
  "Each analysis was run in the graphical interface with the default settings it offers, and the values quoted are those displayed by the application (Figure 5.12 shows one such result panel). An R script in the repository (reproduce/case_studies) repeats each analysis with the application’s own functions; results obtained only from the scripts are marked †.")
R("With the default contrast (RA vs HC on the group column", "To set sex as the second column with 'Adjust for this column as a covariate' we set the model to be ~0 + group + sex and the number of genes (119 up and 138 down) to 257",
  "Setting sex as the second column with 'Adjust for this column as a covariate' changes the model to ~0 + group + sex and the number of significant genes to 257 (119 up and 138 down)")
R("With the default contrast (RA vs HC on the group column", "so 19.5% of the unadjusted hits are still adjustable", "so 19.5% of the unadjusted hits remain significant after adjustment")
R("With the default contrast (RA vs HC on the group column", "When we set 'Filter to one level of this column' = F we see a message that", "Setting 'Filter to one level of this column' to F produces the message")
R("GSE71841 contains CD4+ T cells", "As the application detected the sample, group, sex and batch (dataset) columns, data for all the samples in the array on the Dataset Page is 'Loaded 485,577 probes across 24 samples'.",
  "The application detected the sample, group, sex and batch (dataset) columns, and the Dataset page reports 'Loaded 485,577 probes across 24 samples'.")
R("GSE71841 contains CD4+ T cells", "bias detected (KS = 0.363).", "bias detected (KS = 0.363)'.")
R("Our SVA tab (", "Our SVA tab", "The SVA tab")
R("The SVA tab ('Run SVA-adjusted Analysis'", "We found genomic inflation factor before bacon to be 0.74, bacon inflation to be 0.85 and bacon bias to be -0.119, and 268 significant CpGs in 485,577 when bacon-corrected FDR < 0.05 and 131 hypermethylated and 137 hypomethylated in RA",
  "The genomic inflation factor before bacon was 0.74, the bacon inflation 0.85 and the bacon bias -0.119; 268 of 485,577 CpGs were significant at bacon-corrected FDR < 0.05, 131 hypermethylated and 137 hypomethylated in RA")
R("The SVA tab ('Run SVA-adjusted Analysis'", "In the script, the seeds 1–5 and 1234 are the same in this path.", "In the script, seeds 1–5 and 1234 give the same 268 CpGs.")
heading("Case study 3: there is clear convergence in cross-omics, but we need a chance baseline (cross-omics module)", "Case study 3: apparent convergence in cross-omics needs a chance baseline (cross-omics module)")
R("The Cross-Omics module contains the result tables", "so we need to choose this run intentionally", "so this run must be chosen deliberately")
R("The Cross-Omics module contains the result tables", "and used the average (the default) and smallest FDR CpG with our run integration as the values", "and ran the integration with both the mean (the default) and the smallest-FDR CpG aggregation")
R("With the sex-adjusted expression run, the cards show 233", "because the correlation of genes is based on the sample level, as the samples are not matched.", "because the sample-level correlation that this level requires cannot be computed when the samples are not matched.")
R("There are two practical points to understand.", "There are two practical points to understand. First, the aggregation", "Two practical points follow. First, the aggregation")
R("Two practical points follow.", "as well as the identity of the convergent gene.", "as well as the identity of the convergent gene. Second, the application does not compute a chance baseline, so the expected overlap under independence has to be computed outside it, as above.")
R("To evaluate the behaviour of the multi-omics validation workflow", "the study used systemic sclerosis (SSc) dataset.", "the systemic sclerosis (SSc) dataset GSE117931 was used.")
R("To evaluate the behaviour of the multi-omics validation workflow", "From the data check we get 37 samples", "The data check reports 37 samples")
R("To evaluate the behaviour of the multi-omics validation workflow", "on these samples'. (Table 5.8, Figure 5.15).", "on these samples' (Table 5.8, Figure 5.15).")
# ---- grammar, duplicated references, punctuation, British English
R("The pre-loaded reference data are created by combining", "GSE93272 and GSE110169 (Tasaki et al., 2018) and GSE110169 (Hu et al., 2018)", "GSE93272 (Tasaki et al., 2018) and GSE110169 (Hu et al., 2018)")
R("In the Module-Trait tab, any metadata column", "(Langfelder & Horvath, 2008) (Langfelder et al., 2008).", "(Langfelder & Horvath, 2008; Langfelder et al., 2008).")
R("compare complimentary estimates", "complimentary", "complementary")
R("Shiny applications discussed above sorted by category", "Shiny applications discussed above sorted by category and described in their publications, as opposed to ArthOMix", "Shiny applications discussed above, sorted by category and described as in their publications, compared with ArthOMix")
R("Workflow of the Transcriptomics Module.", "Workflow of the Transcriptomics Module.", "Workflow of the Transcriptomics module.")
R("ArthOMix was developed to identify candidate biomarkers through single-omics", "that uses the Qwen3-8B model, depending on the deployment.", "that uses a hosted or local language model, depending on the deployment.")
R("Dataset tab, Cross-Omics module.", "Source data from the current session results or uploaded tables.", "Source data come from the current session results or from uploaded tables.")
R("which requires paired expression and methylation matrices from the same subjects", "The Multi-Omics module (Figure 5.10), which requires paired expression and methylation matrices from the same subjects that are jointly modelled with DIABLO, SNF and MOFA.",
  "The Multi-Omics module (Figure 5.10) requires paired expression and methylation matrices from the same subjects, which are jointly modelled with DIABLO, SNF and MOFA.")
# ---- user-interface section: Figure 5.6(a)-(c) labels and grammar
R("ArthOMix is a single-page application.", "Figure 5.6 displays the home page and the initial stages of the guided process.", "Figure 5.6(a) to (c) display the home page and the first two steps of the guided workflow.")
R("The home page (", "(Figure 5.6a)", "(Figure 5.6(a))")
R("The home page (", "Start an analysis launches the guided workflow Explore Modules lists each sub-module and a search box jumps to a named sub-module", "Start an analysis launches the guided workflow; Explore Modules lists each sub-module; and a search box jumps to a named sub-module")
R("ArthOMix user interface. (a) Home page", "Figure 5.6: ArthOMix user interface. (a) Home page with", "Figure 5.6(a): ArthOMix user interface: home page with")
R("Start is pressed to launch an analysis", "Start is pressed to launch an analysis, and a dialogue opens for the user to select the omics layer (Figure 5.6b).", "Pressing Start an analysis opens a dialogue in which the user selects the omics layer (Figure 5.6(b)).")
R("Pressing Start an analysis opens a dialogue", "You can change the selection at any time and Exit guide returns", "The selection can be changed at any time, and Exit guide returns")
R("(continued): (b) The Start an analysis dialogue", "Figure 5.6 (continued): (b) The Start an analysis dialogue", "Figure 5.6(b): ArthOMix user interface: the Start an analysis dialogue")
R("Step 1 (Choose data) loads a dataset", "(Figure 5.6c)", "(Figure 5.6(c))")
R("Step 1 (Choose data) loads a dataset", "its validation and the Biomarker Card) Sex differences in RA", "its validation and the Biomarker Card); Sex differences in RA")
R("Step 1 (Choose data) loads a dataset", "Custom (tick the analyses by user; anything that depend on is added automatically)", "Custom (the user ticks the analyses, and anything they depend on is added automatically)")
R("Step 1 (Choose data) loads a dataset", "as well as any problem that would avoid the analysis", "as well as any problem that would prevent the analysis")
R("(continued): (c) Analysis design", "Figure 5.6 (continued): (c) Analysis design", "Figure 5.6(c): ArthOMix user interface: analysis design")
# ---- heading capitalisation / consistency
heading("Multi-omics", "Multi-omics module")
heading("Start analysis feature", "Start an analysis feature")
heading("Analysis guide and choose the design", "Analysis guide and design selection")
# ---- layout: trailing empty paragraphs before References; tall case-study figures
delete_empty_paras([672, 673, 674])
resize("rId22", 3.40, 6.82)   # Figure 5.13 (3.94 x 7.90 in)
resize("rId23", 5.00, 5.66)   # Figure 5.14 (5.83 x 6.60 in)
open(DOC, "w", encoding="utf8").write(xml)
print("\n".join(log)); print(len(log), "edits")
