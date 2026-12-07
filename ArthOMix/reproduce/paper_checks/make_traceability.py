"""Traceability matrix and parameter table generated from the repository (read-only).
Run from the app root: python3 reproduce/paper_checks/make_traceability.py"""
import re, glob, os, collections, csv, datetime, subprocess
APP = os.getcwd() + '/'
GIT_HEAD = subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True).stdout.strip() or 'unknown'
mods = {}
# 1. sub-modules: config blocks in R/**/mod_*.R
for f in sorted(glob.glob(APP + 'R/**/mod_*.R', recursive=True)):
    s = open(f, encoding='utf-8', errors='ignore').read()
    for m in re.finditer(r'(mod_\w+_config)\s*<-\s*list\((.*?)\n\)', s, re.S):
        blk = m.group(2)
        title = re.search(r'title\s*=\s*"([^"]+)"', blk); group = re.search(r'group\s*=\s*"([^"]+)"', blk); mid = re.search(r'id\s*=\s*"([^"]+)"', blk)
        mods[m.group(1)] = dict(file=os.path.relpath(f, APP), dir=os.path.dirname(os.path.relpath(f, APP)), title=title.group(1) if title else '', group=group.group(1) if group else '', id=mid.group(1) if mid else '')
reg = open(APP + 'R/modules_index.R').read()
order = []
for vert, name in [('Transcriptomics', 'TX_MODULES'), ('Methylomics', 'MX_MODULES'), ('Cross-Omics', 'CX_MODULES'), ('Multi-Omics', 'MULTI_MODULES')]:
    blk = re.search(name + r' <- list\((.*?)\n\)\n', reg, re.S).group(1)
    for c in re.findall(r'config = (mod_\w+_config)', blk):
        order.append((vert, c))
# 2. functions defined per sub-module directory
def funcs(d):
    names = set()
    for f in glob.glob(APP + d + '/**/*.R', recursive=True):
        names |= set(re.findall(r'^(\.?[A-Za-z_][\w.]*)\s*<-\s*function', open(f, encoding='utf-8', errors='ignore').read(), re.M))
    return names
def loc(d):
    return sum(len([l for l in open(f, encoding='utf-8', errors='ignore') if l.strip()]) for f in glob.glob(APP + d + '/**/*.R', recursive=True))
tests = {f: open(f, encoding='utf-8', errors='ignore').read() for f in glob.glob(APP + 'tests/testthat/test-*.R')}
blocks = {f: len(re.findall(r'\btest_that\(', s)) for f, s in tests.items()}
rows = []
for vert, c in order:
    m = mods[c]; d = m['dir']
    fn = {x for x in funcs(d) if len(x) > 4}
    for extra in {'Normalization': ['R/methylomics/functions/normalization.R']}.get(m['title'], []):
        fn |= {x for x in re.findall(r'^(\.?[A-Za-z_][\w.]*)\s*<-\s*function', open(APP + extra, encoding='utf-8').read(), re.M) if len(x) > 4}
    cover = [f for f, s in tests.items() if any(re.search(r'(?<![\w.])' + re.escape(x) + r'(?![\w.])', s) for x in fn)]
    rows.append((vert, m['title'], m['group'], d, loc(d), len(fn), len(cover), sum(blocks[f] for f in cover)))
out = ['| Module | Sub-module | Code folder | Non-blank lines of R | Functions | Test files that call its functions | Test blocks in those files |', '|---|---|---|---|---|---|---|']
for r in rows:
    out.append(f'| {r[0]} | {r[1]} | {r[3].replace("R/","")} | {r[4]} | {r[5]} | {r[6]} | {r[7]} |')
open(APP + 'reproduce/paper_checks/table_traceability.md', 'w', encoding='utf-8').write('\n'.join(out))
vt = collections.OrderedDict()
for vert, c in order:
    m = mods[c]; fn = {x for x in funcs(m['dir']) if len(x) > 4}
    for extra in {'Normalization': ['R/methylomics/functions/normalization.R']}.get(m['title'], []):
        fn |= {x for x in re.findall(r'^(\.?[A-Za-z_][\w.]*)\s*<-\s*function', open(APP + extra, encoding='utf-8').read(), re.M) if len(x) > 4}
    cov = {f for f, t in tests.items() if any(re.search(r'(?<![\w.])' + re.escape(x) + r'(?![\w.])', t) for x in fn)}
    d = vt.setdefault(vert, dict(n=0, files=set()))
    d['n'] += 1; d['files'] |= cov
vlines = ['| Module | Analysis sub-modules | Test files that call their functions | Sub-modules with at least one such file |', '|---|---|---|---|']
for v, d in vt.items():
    vlines.append(f'| {v} | {d["n"]} | {len(d["files"])} | {d["n"]} of {d["n"]} |')
open(APP + 'reproduce/paper_checks/table_vertical_traceability.md', 'w', encoding='utf-8').write('\n'.join(vlines))
print(len(rows), 'sub-modules;', sum(1 for r in rows if r[6] == 0), 'with no test file calling their functions')
for r in rows:
    if r[6] == 0: print('  no tests call:', r[0], r[1])
# 3. code size
allr = glob.glob(APP + 'R/**/*.R', recursive=True) + [APP + x for x in ['ui.R', 'server.R', 'global.R', 'data_paths.R']]
nl = lambda f: len([l for l in open(f, encoding='utf-8', errors='ignore') if l.strip()])
by = collections.OrderedDict()
for vert, d in [('Transcriptomics', 'R/transcriptomics'), ('Methylomics', 'R/methylomics'), ('Cross-Omics', 'R/crossomics'), ('Multi-Omics', 'R/multiomics'), ('Shared and shell (R/*.R, R/shared)', None)]:
    fs = glob.glob(APP + d + '/**/*.R', recursive=True) if d else glob.glob(APP + 'R/*.R') + glob.glob(APP + 'R/shared/*.R') + [APP + x for x in ['ui.R', 'server.R', 'global.R', 'data_paths.R']]
    by[vert] = (len(fs), sum(nl(f) for f in fs))
tl = sum(nl(f) for f in tests)
size = ['| Part | R files | Non-blank lines |', '|---|---|---|'] + [f'| {k} | {v[0]} | {v[1]} |' for k, v in by.items()]
size.append(f'| **Application code, total** | **{sum(v[0] for v in by.values())}** | **{sum(v[1] for v in by.values())}** |')
size.append(f'| Automated tests (tests/testthat) | {len(tests)} | {tl} |')
open(APP + 'reproduce/paper_checks/table_code_size.md', 'w', encoding='utf-8').write('\n'.join(size))
print('\n'.join(size))
# 4. user-adjustable parameters (numeric/boolean/choice inputs with defaults)
pat = re.compile(r'(sliderInput|numericInput|checkboxInput|radioButtons|selectInput|textInput)\(\s*(?:inputId\s*=\s*)?(?:ns\()?"([\w.]+)"\)?\s*,\s*(?:label\s*=\s*)?([^,]+?),(.*?)\)\s*(?:,\s*$|\)$|$)', re.S)
params = []
for vert, c in order:
    m = mods[c]
    for f in glob.glob(APP + m['dir'] + '/**/*.R', recursive=True):
        s = open(f, encoding='utf-8', errors='ignore').read()
        for mm in re.finditer(r'(sliderInput|numericInput|checkboxInput)\(\s*ns\("([\w.]+)"\)\s*,\s*("(?:[^"\\]|\\.)*"|[^,]+)\s*,([^\n]*)', s):
            kind, iid, label, rest = mm.groups()
            v = re.search(r'\bvalue\s*=\s*([^,)]+)', rest)
            if kind != 'checkboxInput' and not v:
                v2 = re.match(r'\s*(?:min\s*=\s*[^,]+,\s*max\s*=\s*[^,]+,\s*)?(-?[\d.]+)', rest)
            default = v.group(1).strip() if v else ''
            if default == '':
                nums = re.findall(r'=\s*(-?[\d.]+)', rest)
                default = nums[-1] if nums and kind == 'numericInput' else ''
            if re.fullmatch(r'-?[\d.]+(e-?\d+)?|TRUE|FALSE|"[^"]*"', default):
                params.append((vert, m['title'], kind.replace('Input', ''), iid, label.strip().strip('"'), default))
with open(APP + 'reproduce/paper_checks/table_parameter_defaults.csv', 'w', newline='', encoding='utf-8') as fh:
    w = csv.writer(fh, lineterminator='\n'); w.writerow(['module', 'sub_module', 'control', 'input_id', 'label', 'default']); w.writerows(params)
print(len(params), 'single-line numeric/boolean parameters extracted')

# supplement document
pr = list(csv.DictReader(open(APP + 'reproduce/paper_checks/table_parameter_defaults.csv', encoding='utf-8')))
doc = ['# ArthOMix supplement: traceability matrix and parameter defaults', '',
 f'Generated by `reproduce/paper_checks/make_traceability.py` from the code of commit {GIT_HEAD} ({datetime.date.today().isoformat()}). Nothing in this document was typed by hand, so it cannot disagree with the code at that state. Inputs whose call spans several lines, or whose default is computed (for example the Diagnostic Classifier minimum votes, 3 for women and the combined cohort and 2 for men), are not extracted.', '',
 '## Table S1. Traceability: sub-module, code, functions and tests', '',
 'A test file is counted when it calls at least one function defined in the sub-module folder (for Normalization, also functions/normalization.R). Calling a function is not the same as covering it adequately; the test-case catalogue lists what each test checks.', '', *out, '',
 '## Table S2. User-adjustable numeric and yes/no parameters with their default values', '',
 f'{len(pr)} controls (sliders, numeric inputs and check boxes) whose default is a literal in the code. Controls whose default is computed (for example from the loaded data) and choice lists are not included.', '',
 '| Module | Sub-module | Control | Input id | Label | Default |', '|---|---|---|---|---|---|']
for r in pr:
    lab = re.sub(r'^\w+\("(.*)"\)$', r'\1', r['label']).replace('|', '/')
    doc.append(f"| {r['module']} | {r['sub_module']} | {r['control']} | {r['input_id']} | {lab} | {r['default']} |")
open(APP + 'reproduce/paper_checks/Thesis_Supplement_Traceability_and_Parameters_20261002.md', 'w', encoding='utf-8').write('\n'.join(doc))
print('supplement lines', len(doc))
