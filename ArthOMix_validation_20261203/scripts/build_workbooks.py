#!/usr/bin/env python3
"""Build deliverables D2-D5 and D8 (xlsx/csv) for the ArthOMix validation run of 2026-12-03."""
import os, sys, json, csv
sys.path.insert(0, os.path.dirname(__file__))
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter
import qa_bugs, qa_features, qa_tables

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "deliverables"); os.makedirs(OUT, exist_ok=True)
HEAD = PatternFill("solid", fgColor="1F3864")
SEV = {"CRITICAL": "F8CBAD", "HIGH": "FCE4D6", "MEDIUM": "FFF2CC", "LOW": "E2EFDA"}

def sheet(wb, title, header, rows, widths=None, first=False):
    ws = wb.active if first else wb.create_sheet()
    ws.title = title
    ws.append(header)
    for c in ws[1]:
        c.font = Font(bold=True, color="FFFFFF"); c.fill = HEAD
        c.alignment = Alignment(wrap_text=True, vertical="top")
    for r in rows:
        ws.append(list(r))
    for row in ws.iter_rows(min_row=2):
        for c in row:
            c.alignment = Alignment(wrap_text=True, vertical="top")
    for i, _ in enumerate(header, 1):
        w = (widths[i-1] if widths and i <= len(widths) else 24)
        ws.column_dimensions[get_column_letter(i)].width = w
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions
    return ws

# ---------------- D2 feature inventory ----------------
feats = qa_features.FEATURES + qa_tables.FEATURES_MO
wb = Workbook()
sheet(wb, "Feature status", ["Module", "Sub-module / feature", "Purpose", "Inner tabs", "Testing status", "Test IDs", "Independent verification", "Bugs", "Remarks"],
      feats, [16, 30, 44, 26, 26, 18, 34, 16, 70], first=True)
inv = json.load(open(os.path.join(ROOT, "raw_outputs", "arthomix_qa_inventory_raw.json")))
rows = []
MOD = {"tx_menu": "Transcriptomics", "mx_menu": "Methylomics", "cx_menu": "Cross-Omics", "mo_menu": "Multi-Omics"}
for key, tabs in inv.items():
    if not isinstance(tabs, dict):
        continue
    menu, sub = key.split("/", 1)
    for tab, d in tabs.items():
        if not isinstance(d, dict):
            continue
        tabn = tab.replace("\n", " - ")
        for kind, lab in (("in", "Input"), ("btn", "Action button"), ("dl", "Download"), ("out", "Output")):
            for item in d.get(kind, []) or []:
                parts = str(item).split("|")
                rows.append((MOD.get(menu, menu), sub, tabn, lab, parts[0], parts[1] if len(parts) > 1 else "", " | ".join(parts[2:]) if len(parts) > 2 else ""))
sheet(wb, "Controls (crawled)", ["Module", "Sub-module", "Inner tab", "Kind", "Element id", "Type / label", "Label / default / choices"], rows, [16, 30, 30, 14, 40, 26, 70])
counts = {}
for f in feats:
    k = f[4].split(" /")[0].split(" (")[0] if not f[4].startswith("PASS (with") else "PASS (with issues)"
    counts[k] = counts.get(k, 0) + 1
sheet(wb, "Summary", ["Testing status", "Number of features"], sorted(counts.items()), [34, 20])
sheet(wb, "Legend", ["Status", "Meaning"], [
    ("PASS", "Executed on the live site; behaved as described; no defect found."),
    ("PASS (with issues)", "Executed and produces results; one or more defects or concerns logged."),
    ("PASS (software) / FAIL (...)", "Numbers are computed correctly from the inputs, but the statistical procedure or its inputs make the result unreliable."),
    ("PARTIAL", "Some tabs executed, others not, or a tab gave no output."),
    ("FAIL", "Feature could not produce a valid result on the live site."),
    ("NOT TESTED", "Not executed in this run (reason in Remarks)."),
    ("Crawl note", "The 'Controls (crawled)' sheet is an automatic in-page listing of inputs, buttons, downloads and outputs visible when each tab was first opened (before data-dependent controls appear); it is a floor, not a complete list."),
], [34, 110])
wb.save(os.path.join(OUT, "D2_feature_inventory.xlsx"))

# ---------------- D3 dataset testing ----------------
wb = Workbook()
sheet(wb, "GEO datasets", ["Accession", "Title (GEO record)", "Data type", "Platform", "Samples in series", "Role in this validation", "How loaded", "Compatibility verdict", "Test IDs", "Outcome"],
      qa_tables.DATASETS, [13, 46, 18, 14, 10, 50, 26, 46, 18, 60], first=True)
sheet(wb, "Experiments", ["Test ID", "Dataset", "Module", "Exact parameters", "Result (as displayed / downloaded)", "Independent verification", "Classification"],
      qa_tables.EXPERIMENTS, [12, 40, 28, 46, 60, 40, 40])
up = [
 ("U1", "U1_valid_expr.csv + U1_valid_meta.csv", "Valid 3,000 genes x 72 samples", "Loaded; DE 556 significant", "T080", "PASS"),
 ("U2", "U2_missing2pct_expr.csv", "2% cells NA", "Accepted with no warning; DE 542 significant", "T081", "Gap: no missing-value warning"),
 ("U3", "U3_duplicate_genes_expr.csv", "25 duplicated gene IDs", "Loaded with explicit duplicate warning", "T082", "PASS"),
 ("U4", "U4_meta_10_mismatched_ids.csv", "10 metadata IDs absent from matrix", "Loaded 62 samples; no explicit dropped-sample warning", "T086", "Gap"),
 ("U5", "U5_meta_odd_colnames.csv", "Unusual column names", "Auto-mapped correctly", "T087", "PASS"),
 ("U6", "U6_nonnumeric_cells_expr.csv", "Two non-numeric cells", "Rejected with clear message", "T083", "PASS"),
 ("U7", "U7_rawlike_unlogged_expr.csv", "Raw-like unlogged values", "NOT TESTED", "-", "NOT TESTED"),
 ("U8", "U8_meta_missing_sex_mixed_labels.csv", "15 missing sex values; mixed control labels", "'Sex unknown' column; 'control' treated as third group with warnings", "T088", "PASS (warns)"),
 ("U9", "U9_garbage.csv", "Garbage text", "'1 features x 0 samples'; Upload button stays enabled; stale error text", "T084", "Gap"),
 ("U10", "U10_transposed_expr.csv", "Transposed matrix", "Rejected at load with clear message", "T085", "PASS"),
 ("M1", "M1_gse71841_beta_top20000.csv + meta", "Valid beta matrix 20,000 x 24", "Loaded", "T100b", "PASS"),
 ("M2", "M2_gse71841_beta_15000_plus_celltype_markers.csv", "Valid, includes reference markers", "Loaded", "T119", "PASS"),
 ("M3", "M3_gse71841_meta_PERMUTED_labels.csv", "Negative control", "Loaded", "T120", "PASS"),
 ("CX", "crossomics/transcriptomics_DEG_example.csv + methylomics_DMP_example.csv", "Result tables", "Columns auto-detected", "T129", "PASS"),
 ("MO", "multiomics/gse138746_pbmc_rnaseq_counts.csv, gse138653_methylation_beta_top2000.csv, gse138747_sample_metadata.csv", "Drug-response upload (feature x sample)", "Orientation auto-detected; validated 79 x 18,333 and 79 x 2,000; matched 79/79; activated", "T154", "PASS"),
]
sheet(wb, "Upload handling", ["Case", "File (test_inputs/)", "What it tests", "Observed behaviour", "Test ID", "Verdict"], up, [8, 60, 36, 60, 10, 28])
wb.save(os.path.join(OUT, "D3_dataset_testing_results.xlsx"))

# ---------------- D4 scientific comparison ----------------
wb = Workbook()
sheet(wb, "Comparison", ["ID", "Published finding (Tao et al. 2021)", "ArthOMix result in this run", "Classification", "Comment"],
      qa_tables.COMPARISON, [6, 56, 80, 26, 70], first=True)
sheet(wb, "Read me", ["Item", "Detail"], [
    ("Status", "Reference paper confirmed by the application owner on 3 December 2026. The comparison uses the full text of the article as retrieved from PubMed Central; the Supplementary Methods, figures and tables were not available."),
    ("Reference", "Tao W, Concepcion AN, Vianen M, et al. Multiomics and Machine Learning Accurately Predict Clinical Response to Adalimumab and Etanercept Therapy in Patients With Rheumatoid Arthritis. Arthritis Rheumatol. 2021;73(2):212-222. https://doi.org/10.1002/art.41516 (retrieved from PubMed / PubMed Central, PMID 32909363, PMC7898388)."),
    ("Classes", "MATCH / PARTIAL MATCH / MISMATCH / NOT TESTABLE / NOT IMPLEMENTED / NOT TESTED (not executed in this run)."),
    ("Offline reanalysis", "Rows marked V157 come from scripts/verify_tao2021_like_for_like.R run on the files uploaded to the app in T154 (GSE138746 PBMC counts, 79 patients; GSE138653 betas, 2,000 most variable CpGs). They are an independent check, not output of the application. Raw output: raw_outputs/V157_*."),
    ("Caution", "The analysis pipeline of the paper (normalisation, test, random-forest settings) is described in its supplement and could not be matched exactly; agreement of counts is therefore approximate by design."),
], [14, 150])
wb.save(os.path.join(OUT, "D4_scientific_validation_comparison.xlsx"))

# ---------------- D5 bug register ----------------
order = {"CRITICAL": 0, "HIGH": 1, "MEDIUM": 2, "LOW": 3}
bugs = sorted(qa_bugs.BUGS, key=lambda b: (order[b[1]], b[0]))
hdr = ["ID", "Severity", "Category", "Module", "Title", "Steps to reproduce", "Expected", "Actual", "Evidence (test IDs, files, screenshots)", "Recommendation"]
wb = Workbook()
ws = sheet(wb, "Bug register", hdr, bugs, [8, 11, 18, 30, 50, 50, 36, 70, 40, 56], first=True)
for row in ws.iter_rows(min_row=2):
    row[1].fill = PatternFill("solid", fgColor=SEV[row[1].value])
obs = [
 ("O-01", "Methylomics", "Probe QC result is not propagated to Normalization, DMP, WGCNA or Feature Selection; genotyping 'rs' probes enter the analyses.", "T101, T104, T110"),
 ("O-02", "Methylomics", "Array-type dropdown offers only 'EPIC' for 450K data.", "T100b"),
 ("O-03", "Methylomics", "'Consensus' feature panel can be formed by RF and RF-RFE alone while LASSO, univariate and stability selection select nothing.", "T113"),
 ("O-04", "Methylomics", "Diagnostic Classifier cannot use the dataset loaded on the Dataset tab or the live FS panel.", "T114"),
 ("O-05", "Methylomics", "WGCNA 'Run Functional Enrichment' and Cell-Type 'Compare Methods' give no output and no message; coloc 'Download CSV' disabled.", "T110, T117, T119"),
 ("O-06", "Methylomics", "Covariates are silently cleared when the sex stratum is changed; Candidate CpGs uses the last DMR run without labelling it.", "T106, T112"),
 ("O-07", "Transcriptomics", "Default pooled DE model has no sex or study term although the strategy is labelled 'sex-adjusted'; array weights used in DE but not in the interaction model.", "V010, V013"),
 ("O-08", "Transcriptomics", "Batch correction can be applied a second time to an already corrected matrix; meta-analysis note says 'No batch correction applied' on corrected input.", "T069, T070"),
 ("O-09", "Transcriptomics", "Diagnostic training summary prints whole-cohort class counts next to the training n; no confusion matrix shown.", "T050, V051"),
 ("O-10", "Transcriptomics", "Upload: no warning for NA cells, for dropped samples, or for an unreadable file; age cannot be mapped as covariate.", "T081, T084, T086"),
 ("O-11", "All", "Unrounded 16-digit numbers, p-values displayed as 0, internal object names in UI text ('results$dge_runs', 'sheet.sex', 'script04', 'spec section 28').", "several"),
 ("O-12", "All", "Server timestamps are in a different time zone from the user; confusion matrices labelled Class0/Class1.", "several"),
 ("O-13", "Multi-Omics", "Integration page says 'matches 27 samples, which differs from the harmonised 79 - check the modality selection' for a correctly chosen cell.", "T136"),
 ("O-14", "Cross-Omics", "'Use this data' is silent when there are no session results; help text names a different button.", "T129"),
 ("O-15", "All", "Rapid successive 'Add' clicks on the Sub-modules page can leave a blank page.", "T002"),
]
sheet(wb, "Other observations", ["ID", "Module", "Observation", "Test IDs"], obs, [8, 18, 120, 22])
sev = {}
for b in bugs: sev[b[1]] = sev.get(b[1], 0) + 1
sheet(wb, "Summary", ["Severity", "Count"], [(k, sev.get(k, 0)) for k in order], [14, 10])
wb.save(os.path.join(OUT, "D5_bug_register.xlsx"))
with open(os.path.join(OUT, "D5_bug_register.csv"), "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(hdr); w.writerows(bugs)

# ---------------- D8 recommendations ----------------
wb = Workbook()
sheet(wb, "Recommendations", ["Priority", "Area", "Recommendation", "Related bugs"], qa_tables.RECS, [9, 22, 120, 26], first=True)
wb.save(os.path.join(OUT, "D8_prioritised_recommendations.xlsx"))
print("features", len(feats), "controls", len(rows), "bugs", len(bugs), sev, "status", counts)
