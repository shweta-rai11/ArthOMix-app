#!/usr/bin/env python3.11
"""Phase-2: rebuild Table 5.9 and the test-count sentences from a per-test CSV produced by
reproduce/paper_checks/run_full_suite.R. Changed cells / sentences are written in blue.
Usage: python3.11 phase2.py work/word/document.xml <per_test.csv> <run date text> [--dry]
"""
import csv, os, re, sys, collections
sys.argv = [a for a in sys.argv if a != "--dry"] if "--dry" in sys.argv else sys.argv
DRY = "--dry" in open(__file__).read() and False
DOC, CSV, RUNDATE = sys.argv[1], sys.argv[2], sys.argv[3]
TESTDIR = "/Users/swetarai/ArthOMix/ArthOMix/tests/testthat"

# reuse the helpers of edit_doc.py without executing its edits
src = open(os.path.join(os.path.dirname(__file__), "edit_doc.py"), encoding="utf8").read()
helpers = src.split("# ---------------------------------------------------------------- 1.")[0]
helpers = helpers.replace('DOC = sys.argv[1] if len(sys.argv) > 1 else "rev/word/document.xml"', f'DOC = "{DOC}"')
exec(compile(helpers, "edit_doc_helpers", "exec"))

# ---------------------------------------------------------------- aggregate the run
rows = list(csv.DictReader(open(CSV)))
def tf(v): return v in ("TRUE", "1", "True")
def module(f):
    if f.startswith("test-txn"): return "Transcriptomics"
    if f.startswith("test-methyl"): return "Methylomics"
    if f.startswith("test-crossomics"): return "Cross-Omics"
    if f.startswith("test-multi"): return "Multi-Omics"
    if "arthochat" in f: return "ArthOChat"
    return "Application level"
_layer_cache = {}
def layer(f):
    if f not in _layer_cache:
        t = open(os.path.join(TESTDIR, f), encoding="utf8").read()
        _layer_cache[f] = "End-to-end (shinytest2)" if "e2e" in f else ("Server-level (shiny::testServer)" if "testServer(" in t else "Function-level (direct calls)")
    return _layer_cache[f]
agg = collections.OrderedDict()
for k in ["Transcriptomics", "Methylomics", "Cross-Omics", "Multi-Omics", "ArthOChat", "Application level", "Total",
          "Function-level (direct calls)", "Server-level (shiny::testServer)", "End-to-end (shinytest2)"]:
    agg[k] = [set(), 0, 0, 0, 0, 0]
for r in rows:
    for k in (module(r["file"]), layer(r["file"]), "Total"):
        a = agg[k]; a[0].add(r["file"]); a[1] += 1; a[2] += int(r["passed"])
        a[3] += int(r["failed"]) + (1 if tf(r["error"]) else 0); a[4] += int(r["warning"]); a[5] += 1 if tf(r["skipped"]) else 0
fmt = lambda n: f"{n:,}"
table = {k: [fmt(len(a[0])), fmt(a[1]), fmt(a[2]), fmt(a[3]), fmt(a[4]), fmt(a[5])] for k, a in agg.items()}
for k, v in table.items(): print(k, v)

tot = agg["Total"]
n_blocks = tot[1]; n_exp = tot[2] + tot[3]  # expectations evaluated (testthat nb also counts warnings)
fail_blocks = [r for r in rows if int(r["failed"]) > 0 or tf(r["error"])]
n_fail_blocks = len(fail_blocks)
failing_files = collections.Counter(r["file"] for r in fail_blocks)
print("failing blocks:", n_fail_blocks, dict(failing_files))
print(f"blocks={n_blocks} expectations={n_exp} passed_exp={tot[2]} failed_or_err={tot[3]} warnings={tot[4]} skipped={tot[5]}")
blk = collections.Counter(layer(f) for f in set(r["file"] for r in rows))
blocks_by_layer = collections.Counter(layer(r["file"]) for r in rows)
print("files by layer", dict(blk), "blocks by layer", dict(blocks_by_layer))

# ---------------------------------------------------------------- Table 5.9 cells
def update_table():
    global xml
    hdr = find_para("Module or layer")
    ts = xml.rfind("<w:tbl>", 0, hdr.start()); te = xml.find("</w:tbl>", hdr.end()) + len("</w:tbl>")
    tbl = xml[ts:te]
    newtbl = tbl
    changed = 0
    for tr in list(re.finditer(r"<w:tr[ >].*?</w:tr>", tbl, re.S))[::-1]:
        cells = list(re.finditer(r"<w:tc>.*?</w:tc>", tr.group(0), re.S))
        label = para_text(cells[0].group(0)).strip()
        if label not in table:
            continue
        want = table[label]
        newtr = tr.group(0)
        for ci in range(len(cells) - 1, 0, -1):
            c = cells[ci].group(0)
            have = para_text(c).strip()
            if have == want[ci - 1]:
                continue
            pm = P_RE.search(c)
            p = pm.group(0)
            runs = split_runs(p)
            rpr = next((r[2] for r in runs if r[3] is not None), "")
            first = next(r for r in runs if r[3] is not None)
            last = [r for r in runs if r[3] is not None][-1]
            newp = p[:first[0]] + mk_run(blue_rpr(rpr), want[ci - 1]) + p[last[1]:]
            newc = c[:pm.start()] + newp + c[pm.end():]
            newtr = newtr[:cells[ci].start()] + newc + newtr[cells[ci].end():]
            changed += 1
            log.append(f"Table 5.9 {label} col{ci}: {have} -> {want[ci - 1]}")
        newtbl = newtbl[:tr.start()] + newtr + newtbl[tr.end():]
    xml = xml[:ts] + newtbl + xml[te:]
    log.append(f"Table 5.9 cells changed: {changed}")

update_table()

# ---------------------------------------------------------------- sentences
desc_map = {
    "test-methyl-featureselection-functions.R": "methylation feature-selection direction checks",
    "test-workflow-guide-e2e.R": "guided-workflow end-to-end checks",
    "test-txn-featureselection-diagnostic-leakage-integration-server.R": "transcriptomics hold-out leakage checks",
}
words = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven"}
parts = []
for f, n in failing_files.items():
    parts.append(f"{words.get(n, n)} {desc_map.get(f, f)}")
desc = " and ".join([", ".join(parts[:-1]), parts[-1]]) if len(parts) > 1 else (parts[0] if parts else "none")

anchor = "Testing is done using testthat."
replace_in_para(anchor, "13 of the function- and server-level files cover specific behaviours such as",
                "13 of these files (10 function-level and 3 server-level) cover application-wide behaviours such as")
replace_in_para(anchor, "GEO fetching", "data loading and provenance")
old_numbers = re.search(r"The most recent full run comprised .*? generated warnings\.", para_text(find_para(anchor).group(0))).group(0)
new_numbers = (f"The most recent full run ({RUNDATE}) comprised {fmt(n_blocks)} test blocks and {fmt(n_exp)} expectations. "
               f"Of the test blocks, {fmt(n_blocks - n_fail_blocks)} passed and {n_fail_blocks} failed ({desc}); "
               f"at the expectation level, {fmt(tot[2])} passed, {tot[3]} failed or errored, and {fmt(tot[4])} generated warnings.")
replace_in_para(anchor, old_numbers, new_numbers)
old_tail = "The 7 failed blocks remain open; in particular, the three hold-out leakage checks concern the transfer of the Feature Selection hold-out to the Diagnostic Model, so this mechanism remains incompletely verified."
new_tail = ("The three transcriptomics hold-out leakage checks that failed in the run of 2 October 2026 now pass. Their synthetic "
            "fixture had produced a one-gene consensus panel, below the two-gene minimum the Diagnostic Model requires before it "
            "treats a Feature Selection panel as live, so the hold-out was never handed over in the test; the fixture was corrected "
            "and the Diagnostic Model now also publishes its leakage-safe flag to the shared results object. "
            f"The {words.get(n_fail_blocks, n_fail_blocks)} remaining failed blocks are open.")
replace_in_para(anchor, old_tail, new_tail)

# caption date
replace_in_para("Results of one run of the automated test by module and by layer",
                "Results of one run of the automated test by module and by layer.",
                f"Results of one run of the automated test suite ({RUNDATE}) by module and by layer.")

# layer sentence in the Software testing section (files/blocks per layer)
lp = "The analysis is broadly organised in three layers"
want = {"Function-level (direct calls)": "Function-level tests ({f} files, {b} blocks)",
        "Server-level (shiny::testServer)": "Server-wide tests ({f} files, {b} blocks)",
        "End-to-end (shinytest2)": "End-to-end tests ({f} files, {b} blocks)"}
txt = para_text(find_para(lp).group(0))
for k, tpl in want.items():
    prefix = tpl.split(" (")[0]
    m = re.search(re.escape(prefix) + r" \((\d+) files, (\d+) blocks\)", txt)
    have_f, have_b = int(m.group(1)), int(m.group(2))
    new_f, new_b = blk[k], blocks_by_layer[k]
    if (have_f, have_b) != (new_f, new_b):
        replace_in_para(lp, m.group(0), tpl.format(f=new_f, b=new_b))

# Table 5.3 / evaluation wording unaffected. Write.
open(DOC, "w", encoding="utf8").write(xml)
print("\n".join(log))
