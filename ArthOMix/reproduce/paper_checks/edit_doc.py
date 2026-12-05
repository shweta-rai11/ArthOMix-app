#!/usr/bin/env python3.11
"""Phase-1 edits to ARTHOMIX_DRAFT_revised.docx (unpacked in rev/): everything that does not depend on
the new test-suite numbers. New/changed text is coloured blue (0000FF); removed text is removed.
Usage: python3.11 edit_doc.py rev/word/document.xml  (edits in place; also edits rev/word/settings.xml)
"""
import re, sys, os, json

BLUE = "0000FF"
DOC = sys.argv[1] if len(sys.argv) > 1 else "rev/word/document.xml"
xml = open(DOC, encoding="utf8").read()
log = []

# ---------------------------------------------------------------- helpers
P_RE = re.compile(r"<w:p[ >].*?</w:p>", re.S)
R_RE = re.compile(r"<w:r[ >].*?</w:r>", re.S)
T_RE = re.compile(r"<w:t(?: [^>]*)?>(.*?)</w:t>", re.S)

def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")

def unesc(s):
    return s.replace("&lt;", "<").replace("&gt;", ">").replace("&amp;", "&")

def para_text(p):
    return "".join(unesc(t) for t in T_RE.findall(p))

def body_paras():
    return list(P_RE.finditer(xml))

def find_para(anchor, must_be_unique=True):
    hits = [m for m in P_RE.finditer(xml) if anchor in para_text(m.group(0))]
    if must_be_unique and len(hits) != 1:
        raise SystemExit(f"anchor not unique ({len(hits)}): {anchor[:80]}")
    return hits[0]

RPR_AFTER_COLOR = ["spacing", "w", "kern", "position", "sz", "szCs", "highlight", "u", "effect", "bdr",
                   "shd", "fitText", "vertAlign", "rtl", "cs", "em", "lang", "eastAsianLayout",
                   "specVanish", "oMath"]

def blue_rpr(rpr):
    """Return the run properties with any colour/RedText removed and a blue colour inserted in schema order."""
    if rpr is None:
        rpr = "<w:rPr></w:rPr>"
    rpr = re.sub(r"<w:color [^>]*/>", "", rpr)
    rpr = re.sub(r'<w:rStyle w:val="RedText"/>', "", rpr)
    inner = rpr[len("<w:rPr>"):-len("</w:rPr>")] if rpr.startswith("<w:rPr>") else ""
    if rpr == "<w:rPr/>":
        inner = ""
    color = f'<w:color w:val="{BLUE}"/>'
    pos = len(inner)
    for tag in RPR_AFTER_COLOR:
        m = re.search(rf"<w:{tag}[ />]", inner)
        if m and m.start() < pos:
            pos = m.start()
    return "<w:rPr>" + inner[:pos] + color + inner[pos:] + "</w:rPr>"

def plain_rpr(rpr):
    return rpr or ""

def split_runs(p):
    """Return list of (start, end, rpr, text) for simple text runs of a paragraph (in order)."""
    out = []
    for m in R_RE.finditer(p):
        r = m.group(0)
        if "<w:drawing" in r or "<w:fldChar" in r or "<w:instrText" in r or "<w:tab/>" in r or "<w:br" in r:
            if "<w:t" in r and ("<w:tab/>" in r or "<w:br" in r):
                pass  # mixed run: treated as opaque below
            out.append((m.start(), m.end(), None, None))
            continue
        ts = T_RE.findall(r)
        if not ts:
            out.append((m.start(), m.end(), None, None))
            continue
        rpr = re.search(r"<w:rPr>.*?</w:rPr>|<w:rPr/>", r, re.S)
        out.append((m.start(), m.end(), rpr.group(0) if rpr else "", "".join(unesc(t) for t in ts)))
    return out

def mk_run(rpr, text):
    return f'<w:r>{rpr}<w:t xml:space="preserve">{esc(text)}</w:t></w:r>'

def replace_in_para(anchor, old, new, blue=True, count_expected=1):
    """Replace `old` by `new` inside the paragraph containing `anchor`; `new` is written as a blue run."""
    global xml
    pm = find_para(anchor)
    p = pm.group(0)
    runs = split_runs(p)
    texts = [(t or "") for (_, _, _, t) in runs]
    full = "".join(texts)
    n = full.count(old)
    if n != count_expected:
        raise SystemExit(f"'{old[:60]}' found {n}x in paragraph {anchor[:40]}")
    newp = p
    # process the single occurrence: map char offsets to runs
    start = full.find(old)
    end = start + len(old)
    off = 0
    pieces = []  # (run_index, local_start, local_end)
    for i, (s, e, rpr, t) in enumerate(runs):
        if t is None:
            continue
        rs, re_ = off, off + len(t)
        off = re_
        if re_ <= start or rs >= end:
            continue
        pieces.append((i, max(start, rs) - rs, min(end, re_) - rs))
    # rebuild the affected runs from last to first
    first_rpr = runs[pieces[0][0]][2]
    for k, (i, ls, le) in reversed(list(enumerate(pieces))):
        s, e, rpr, t = runs[i]
        before, after = t[:ls], t[le:]
        parts = []
        if before:
            parts.append(mk_run(rpr, before))
        if k == 0 and new:
            parts.append(mk_run(blue_rpr(first_rpr) if blue else first_rpr, new))
        if after:
            parts.append(mk_run(rpr, after))
        newp = newp[:s] + "".join(parts) + newp[e:]
    xml = xml[:pm.start()] + newp + xml[pm.end():]
    log.append(f"replace in [{anchor[:40]}]: '{old[:50]}' -> '{new[:50]}'")

def delete_para(anchor):
    global xml
    pm = find_para(anchor)
    xml = xml[:pm.start()] + xml[pm.end():]
    log.append(f"deleted paragraph [{anchor[:60]}]")

# ---------------------------------------------------------------- 1. hold-out / leakage wording
replace_in_para(
    "these samples are reused as the test set for the Diagnostic Model",
    "Three automated checks of this hold-out transfer failed in the most recent test run (see Software testing), so the hand-off remains incompletely verified.",
    "An integration test runs the two sub-modules against one shared results object and checks that the test "
    "set the Diagnostic Model actually scores is exactly the hold-out that Feature Selection reserved (see Software testing).")

replace_in_para(
    "The application was developed to address the problem of producing overly optimistic results",
    "Feature selection naturally holds out a set, which is passed on to the classifier; three automated checks of this hand-off failed in the most recent test run, so the hold-out transfer mechanism remains incompletely verified (see Software testing).",
    "Feature selection holds out a set, which is passed on to the classifier, and an integration test verifies that "
    "the classifier's test set is exactly that hold-out (see Software testing).")

delete_para("Incompletely verified hold-out transfer. Three transcriptomics hold-out leakage checks")

replace_in_para(
    "This chapter claims that ArthOMix integrates the analyses detailed in the Implementation section",
    "and that the safeguards against overly optimistic estimates exist as described, with the exception that the transfer of the Feature Selection hold-out to the Diagnostic Model remains incompletely verified while three hold-out leakage tests remain failed. It does not assert that all leakage safeguards operate correctly, that the biomarkers",
    "and that the safeguards against overly optimistic estimates exist and behave as the tests describe. "
    "It does not assert that the biomarkers")

# ---------------------------------------------------------------- 2. Cohort Harmonisation spelling
replace_in_para("In this module, there are nine parts", "Cohort Harmonization", "Cohort Harmonisation")

# ---------------------------------------------------------------- 3. stale Table 12 cross-reference
replace_in_para("The same temperature is set for the Anthropic back-end", " (Table 12)", "", blue=False)

# ---------------------------------------------------------------- 4. caption punctuation, then chapter numbering
replace_in_para("Figure 10 Dataset Workspace, Multi-Omics module", "Figure 10 Dataset", "Figure 10: Dataset", blue=False)
replace_in_para("Figure 11. ArthOChat panel opened", "Figure 11. ArthOChat", "Figure 11: ArthOChat", blue=False)
replace_in_para("The home page (Fig. 6a)", "Fig. 6a", "Figure 6a", blue=False)
replace_in_para("display each module", "Figures 7 through 11 display", "Figures 5.7 to 5.11 display")

def renumber_all():
    """Figure N / Table N -> Figure 5.N / Table 5.N in every text run between the end of the TOC and the
    References heading; the changed label is written as a blue run."""
    global xml
    paras = body_paras()
    toc_end = max(i for i, m in enumerate(paras) if 'w:val="TOC' in m.group(0))
    refs = [i for i, m in enumerate(paras) if '<w:pStyle w:val="Heading1"/>' in m.group(0) and para_text(m.group(0)).strip() == "References"]
    ref_idx = refs[0]
    pat = re.compile(r"\b(Figure|Table)s? (\d{1,2})(?!\d|\.\d)")
    n_changed = 0
    new_chunks = []
    last = 0
    for i, m in enumerate(paras):
        if i <= toc_end or i >= ref_idx:
            continue
        p = m.group(0)
        if "<w:drawing" in p and not pat.search(para_text(p)):
            continue
        runs = split_runs(p)
        newp = p
        for (s, e, rpr, t) in reversed(runs):
            if t is None or not pat.search(t):
                continue
            parts = []
            pos = 0
            for mm in pat.finditer(t):
                if mm.start() > pos:
                    parts.append(mk_run(rpr, t[pos:mm.start()]))
                parts.append(mk_run(blue_rpr(rpr), f"{mm.group(1)} 5.{mm.group(2)}"))
                pos = mm.end()
                n_changed += 1
            if pos < len(t):
                parts.append(mk_run(rpr, t[pos:]))
            newp = newp[:s] + "".join(parts) + newp[e:]
        if newp != p:
            new_chunks.append((m.start(), m.end(), newp))
    for s, e, newp in reversed(new_chunks):
        xml = xml[:s] + newp + xml[e:]
    log.append(f"renumbered {n_changed} figure/table labels to chapter style 5.N")

renumber_all()

# ---------------------------------------------------------------- 5. headings: trim trailing spaces, drop the empty Heading3
def tidy_headings():
    global xml
    paras = body_paras()
    chunks = []
    for m in paras:
        p = m.group(0)
        st = re.search(r'<w:pStyle w:val="(Heading[123])"/>', p)
        if not st:
            continue
        txt = para_text(p)
        if txt.strip() == "" and "<w:drawing" not in p and "<w:bookmarkStart" not in p:
            chunks.append((m.start(), m.end(), ""))
            log.append("removed empty heading paragraph")
            continue
        if txt != txt.rstrip():
            runs = split_runs(p)
            # trim trailing whitespace from the last text run(s)
            newp = p
            extra = len(txt) - len(txt.rstrip())
            for (s, e, rpr, t) in reversed(runs):
                if t is None or extra == 0:
                    continue
                cut = min(extra, len(t) - len(t.rstrip()))
                if cut:
                    t2 = t[:len(t) - cut]
                    newp = newp[:s] + (mk_run(rpr, t2) if t2 else "") + newp[e:]
                    extra -= cut
            chunks.append((m.start(), m.end(), newp))
            log.append(f"trimmed heading '{txt.strip()[:40]}'")
    for s, e, newp in reversed(chunks):
        xml = xml[:s] + newp + xml[e:]

tidy_headings()

# ---------------------------------------------------------------- 6. Table of contents entries follow the headings
def refresh_toc():
    global xml
    paras = body_paras()
    heads = {}
    for m in paras:
        p = m.group(0)
        if re.search(r'<w:pStyle w:val="Heading[123]"/>', p):
            for bm in re.findall(r'<w:bookmarkStart[^>]*w:name="(_Toc\d+)"', p):
                heads[bm] = para_text(p).strip()
    chunks = []
    n = 0
    for m in paras:
        p = m.group(0)
        if 'w:val="TOC' not in p:
            continue
        a = re.search(r'<w:hyperlink w:anchor="(_Toc\d+)"', p)
        if not a or a.group(1) not in heads:
            continue
        want = heads[a.group(1)]
        # the entry text is the first text run inside the hyperlink (before the <w:tab/>)
        hl = re.search(r"<w:hyperlink[^>]*>.*?</w:hyperlink>", p, re.S).group(0)
        first = re.search(r"<w:r>(?:(?!<w:tab/>).)*?<w:t[^>]*>(.*?)</w:t></w:r>", hl, re.S)
        if not first:
            continue
        have = unesc(first.group(1))
        if have.strip() != want:
            newhl = hl[:first.start(1)] + esc(want) + hl[first.end(1):]
            chunks.append((m.start() + p.find(hl), m.start() + p.find(hl) + len(hl), newhl))
            n += 1
            log.append(f"TOC: '{have}' -> '{want}'")
    for s, e, newhl in reversed(chunks):
        xml = xml[:s] + newhl + xml[e:]
    log.append(f"TOC entries updated: {n}")

refresh_toc()

# ---------------------------------------------------------------- 7. shrink the screenshot figures (6-11) to 80 % width
NEW_IMAGES = json.loads(os.environ.get("NEW_IMAGES", "{}"))  # {"rId13": [w_px, h_px], ...}
def shrink_figures():
    global xml
    scale = 0.8
    emu_in = 914400
    for rid in ["rId13", "rId14", "rId15", "rId16", "rId17", "rId18", "rId19", "rId20"]:
        idx = xml.find(f'r:embed="{rid}"')
        if idx < 0:
            raise SystemExit("missing " + rid)
        # the <w:drawing> enclosing this embed
        ds = xml.rfind("<w:drawing>", 0, idx)
        de = xml.find("</w:drawing>", idx) + len("</w:drawing>")
        d = xml[ds:de]
        ext = re.search(r'<wp:extent cx="(\d+)" cy="(\d+)"/>', d)
        cx, cy = int(ext.group(1)), int(ext.group(2))
        ncx = int(round(6.5 * scale * emu_in))
        if rid in NEW_IMAGES:
            w, h = NEW_IMAGES[rid]
            ncy = int(round(ncx * h / w))
        else:
            ncy = int(round(cy * ncx / cx))
        d2 = d.replace(f'<wp:extent cx="{cx}" cy="{cy}"/>', f'<wp:extent cx="{ncx}" cy="{ncy}"/>')
        d2 = re.sub(r'<a:ext cx="\d+" cy="\d+"/>', f'<a:ext cx="{ncx}" cy="{ncy}"/>', d2, count=1)
        xml = xml[:ds] + d2 + xml[de:]
        log.append(f"{rid}: {cx/emu_in:.2f}x{cy/emu_in:.2f} in -> {ncx/emu_in:.2f}x{ncy/emu_in:.2f} in")

shrink_figures()

open(DOC, "w", encoding="utf8").write(xml)

# ---------------------------------------------------------------- 8. settings: ask Word to refresh fields (TOC page numbers) on open
sp = os.path.join(os.path.dirname(DOC), "settings.xml")
s = open(sp, encoding="utf8").read()
if "<w:updateFields" not in s:
    for tag in ("<w:hdrShapeDefaults", "<w:footnotePr", "<w:endnotePr", "<w:compat"):
        k = s.find(tag)
        if k > 0:
            s = s[:k] + '<w:updateFields w:val="true"/>' + s[k:]
            break
    open(sp, "w", encoding="utf8").write(s)
    log.append("settings.xml: updateFields=true")

print("\n".join(log))
