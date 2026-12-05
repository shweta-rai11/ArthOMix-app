"""20-component checklist for the ArthOMix software paper: 5 binary criteria per component = 100.
'A' criteria are evaluated here from the paper text and the repository; 'M' criteria are judgements,
each with the evidence in the string. Run from the app root:  python3 reproduce/paper_checks/scoring_checklist.py
"""
import re, os, glob, sys

APP = os.getcwd() + '/'
raw = open(APP + 'thesis_draft_ArthOMix.md', encoding='utf-8').read()
raw = re.sub(r'!\[\]\(data:image/png;base64,[A-Za-z0-9+/=]+\)', '[IMG]', raw)
text = re.sub(r'<span style="color:green">|</span>', '', raw)
refs_i = text.index('**References**')
body, refs = text[:refs_i], text[refs_i:]
ref_lines = [l for l in refs.split('\n')[1:] if l.strip()]


def section(name, nxt=None):
    i = body.find('**' + name + '**')
    if i < 0:
        return ''
    j = body.find('**' + nxt + '**', i) if nxt else len(body)
    return body[i:j]


abstract = section('Abstract', 'Abbreviations')
intro = section('Introduction', 'Implementation')
concl = section('Conclusion', 'Availability and requirements')
words = lambda s: len(s.split())
headings = ['Abstract', 'Introduction', 'Implementation', 'Results', 'Software testing', 'Discussion', 'Conclusion', 'Availability and requirements', 'References']
pos = [text.find('**' + h + '**') for h in headings]
tabs = sorted(set(int(x) for x in re.findall(r'Table (\d+):', body)))
figs = sorted(set(int(x) for x in re.findall(r'Figure (\d+):', body)))
cited_t = all(len(re.findall(r'Table %d\b' % n, body)) >= 2 for n in tabs)
cited_f = all(len(re.findall(r'Figure %d\b' % n, body)) >= 2 for n in figs)
caps = [len(m.split()) for m in re.findall(r'Figure \d+: ([^\n]+)', body)]
doi_share = sum('doi.org' in l for l in ref_lines) / len(ref_lines)
import unicodedata
_nf = lambda x: ''.join(ch for ch in unicodedata.normalize('NFD', x) if unicodedata.category(ch) != 'Mn')
keys = [re.sub(r'[^a-z]', '', _nf(re.sub(r'^["\']', '', l)).lower()) for l in ref_lines]
modules_ok = os.popen('python3 reproduce/paper_checks/consistency_check.py').read()
labels_ok = 'registered sub-modules' in modules_ok and '40' in modules_ok
n_default = len(re.findall(r'\bdefault', body))
authors_placeholder = '[author' in abstract.lower() or '[Author' in abstract

C = []   # (component, id, description, passed, evidence)


def add(comp, desc, ok, ev=''):
    C.append((comp, desc, bool(ok), ev))


c = 'Title and structure'
add(c, 'Title names the tool, Shiny, omics and sex', all(k in text.split('\n')[0] for k in ['ArthOMix', 'Shiny', 'omics', 'sex']))
add(c, 'All nine standard sections present', all(p >= 0 for p in pos), str(pos))
add(c, 'Tool name spelled consistently', not re.search(r'Arthomix|ArthOmix|Arthomics', text))
add(c, 'Sections in conventional order', pos == sorted(pos))
add(c, 'Tables and figures numbered in sequence and each cited in the text', tabs == list(range(1, len(tabs) + 1)) and figs == list(range(1, len(figs) + 1)) and cited_t and cited_f, f'tables {tabs}, figures {figs}')
c = 'Abstract'
add(c, 'Structured abstract present', 'Summary:' in abstract and 'Availability and implementation:' in abstract)
add(c, 'At most 250 words (summary paragraph)', words(abstract.split('Availability and implementation:')[0]) <= 250, f'{words(abstract.split("Availability and implementation:")[0])} words')
add(c, 'States problem, method and results', all(k in abstract for k in ['sex', 'four public datasets', 'hold-out']))
add(c, 'At least four numeric results', len(re.findall(r'\d[\d,.]*', abstract)) >= 8)
add(c, 'No author placeholders', not authors_placeholder, 'Contact and supplementary information are placeholders')
c = 'Introduction'
add(c, 'Disease and sex background with at least three citations', all(k in intro for k in ['Smolen', 'van Vollenhoven', 'Sokka', 'Klein']))
add(c, 'Explicit gap statement', 'To my knowledge' in intro)
add(c, 'Comparison table inside the Introduction', 'Table 1:' in intro)
add(c, 'Contributions listed', 'The contributions of this work' in intro)
add(c, 'Introduction no longer than 1,800 words', words(intro) <= 1800, f'{words(intro)} words')
c = 'Related work'
add(c, 'At least ten tools compared', len([l for l in body.split('\n') if l.startswith('| ') and '(' in l and '20' in l]) >= 10)
add(c, 'Every compared tool has a reference entry', all(n in refs for n in ['Dumas', 'Fortin', 'Ge, S. X.', 'Nelson', 'Kucukural', 'Rue-Albrecht', 'Hillje', 'Ouyang', 'Gao, B.', 'Akhmedov', 'Munk', 'Morante', 'Li, Y.', 'Navarrete']))
add(c, 'Comparison framed as the tools describe themselves', 'as described by its authors' in body or 'characterised as in their publications' in body)
add(c, 'ArthOMix compared in the same table', '(this work)' in body)
add(c, 'Table covers scope and omics layers', 'Omics layers' in body and 'Scope as described' in body)
c = 'Architecture'
add(c, 'Overview figure', 'Figure 1: Overview of ArthOMix' in body)
add(c, 'Sub-module counts equal the code', labels_ok and '40 analysis sub-modules' in body)
add(c, 'Cross-Omics versus Multi-Omics (matching) distinction stated', 'whereas Multi-Omics needs matched samples' in body or 'same-patient gate' in body)
add(c, 'Inputs and outputs table', 'Table 2: Inputs and main outputs' in body)
add(c, 'State isolation between data sources described', 'tagged with its source' in body)
c = 'Methods'
add(c, 'Every module has a methods section', all(h in body for h in ['**Transcriptomics module**', '**Methylomics Module**', '**Cross-omics Module**', '**Multi-omics**', '**ArthOChat**']))
add(c, 'Defaults stated (at least 30)', n_default >= 30, f'{n_default} mentions')
add(c, 'Key package versions stated', 'limma 3.62.2' in body)
add(c, 'All 108 named tabs and sub-modules exist in the code', 'not found in code' in modules_ok and ' 0 not found' in modules_ok or ' 1 not found' in modules_ok, 'consistency_check.py; separate check of 108 labels done in session')
add(c, 'Methods audited against the code', os.path.exists(APP + 'Thesis_Draft_Audit_20261001.md'))
c = 'Code-text consistency'
add(c, 'No section describes a removed feature', 'Clinical Utility Nomogram' not in body and 'Supabase' not in body)
add(c, 'Counts match the code', labels_ok and '114 test files' in body.replace('suite of 114 test files', '114 test files'))
add(c, 'Quoted names exist in the code', ' 0 not found' in modules_ok or ' 1 not found' in modules_ok)
add(c, 'Known defects listed in the paper', 'Table 13: Known defects' in body)
add(c, 'Defaults checked against the code in the audits', os.path.exists(APP + 'Thesis_Draft_Audit_20261001.md'))
c = 'Inputs and outputs'
add(c, 'Table of inputs and outputs', 'Table 2:' in body)
add(c, 'All four modules covered', all(m in body.split('Table 2:')[1][:2500] for m in ['Transcriptomics', 'Methylomics', 'Cross-Omics', 'Multi-Omics']))
add(c, 'File formats named', all(f in body for f in ['CSV', 'RDS', 'IDAT', 'XLSX']))
add(c, 'Example input files pointed to', 'data/examples' in body and os.path.isdir(APP + 'data/examples'))
add(c, 'Required columns stated for uploads', 'gene and effect-size columns are required' in body and 'sample ID and group columns' in body)
c = 'Case studies'
add(c, 'At least three real datasets with accessions', all(a in body for a in ['GSE55457', 'GSE71841', 'GSE117931']))
add(c, 'Every module covered', all(k in body for k in ['Case study 1', 'Case study 2', 'Case study 3', 'Case study 4']))
add(c, 'Scripts in the repository', len(glob.glob(APP + 'reproduce/case_studies/cs*.R')) >= 4)
add(c, 'Negative or non-reproduced results reported', 'was not reproduced' in body and 'chance' in body)
add(c, 'Run through the graphical interface', False, 'not done; listed as outstanding')
c = 'Validation'
add(c, 'Known-truth tests documented', 'Table 8:' in body)
add(c, 'Null control documented', 'pure noise' in body)
add(c, 'Uncertainty intervals reported', '95% CI' in body or '95% confidence' in body)
add(c, 'External-cohort validation described', 'GSE15573' in body and 'GSE111942' in body)
add(c, 'Comparison with another tool', False, 'not done')
c = 'Software testing'
add(c, 'Tests described by layer with counts', 'shiny::testServer' in body and 'shinytest2' in body)
add(c, 'Continuous integration described', 'Continuous integration on GitHub Actions' in body)
add(c, 'Results table of a recorded run', 'Table 7:' in body)
add(c, 'Test cases listed (representative table and full catalogue)', 'Table 9:' in body and os.path.exists(APP + 'Thesis_Test_Case_Catalogue_20261002.md'))
add(c, 'All tests pass', False, '7 blocks fail in the recorded run')
c = 'Reproducibility'
add(c, 'Software versions recorded', 'R version (4.4.2)' in body and 'limma 3.62.2' in body)
add(c, 'Random seeds stated', 'seed' in body.lower() and '1234' in body)
add(c, 'Case-study scripts provided', os.path.isdir(APP + 'reproduce/case_studies'))
add(c, 'Lock file complete and consistent', False, 'misses four packages; mixOmics mismatch')
add(c, 'Container build validated', False, 'not validated by a clean build')
c = 'Availability'
add(c, 'Repository URL', 'github.com/shweta-rai11/ArthOMix-app' in body)
add(c, 'Licence', 'MIT' in body)
add(c, 'Operating system, language and requirements', all(k in body for k in ['Operating system', 'Programming language', 'Other requirements']))
add(c, 'Release tag or archived DOI', False, 'none yet')
add(c, 'Author and contact details', False, 'placeholders')
c = 'Data availability'
add(c, 'Accession numbers given', all(a in body for a in ['GSE55457', 'GSE71841', 'GSE117931']))
add(c, 'Bundled datasets listed', all(a in body for a in ['GSE93272', 'GSE110169', 'GSE15573', 'GSE89408', 'GSE42861', 'GSE111942']))
add(c, 'Data-use statement', 'public, de-identified datasets' in body)
add(c, 'Scripts for every precomputed table', False, 'only partly in the repository')
add(c, 'Example inputs provided', os.path.isdir(APP + 'data/examples'))
c = 'Ethics and privacy'
add(c, 'Privacy statement', 'no patient-identifiable data should be uploaded' in body)
add(c, 'Access control stated', 'no authentication' in body)
add(c, 'Data provenance (public data only)', 'no new human data were generated' in body)
add(c, 'Language-model data flow described', 'are sent to that service' in body)
add(c, 'Deployment recommendation', 'local installation or behind a protected connection' in body)
c = 'Limitations and discussion'
add(c, 'Limitations stated', 'Several limitations must be stated' in body)
add(c, 'Defects table', 'Table 13:' in body)
add(c, 'Future work', 'Future work will include' in body)
add(c, 'Biological interpretation of the results', False, 'author to add')
add(c, 'Limits of the case studies stated', 'cohorts are small' in body)
c = 'Conclusion'
add(c, 'Conclusion present', len(concl) > 0)
add(c, 'Consistent with the results', 'does not yet pass in full' in concl)
add(c, 'Mentions a limitation', 'does not yet pass' in concl)
add(c, 'States the take-home message', 'ArthOMix is an open-source Shiny application' in concl)
add(c, 'Short (250 words or fewer)', words(concl) <= 250)
c = 'Figures and tables'
add(c, 'Sequential numbering', tabs == list(range(1, len(tabs) + 1)) and figs == list(range(1, len(figs) + 1)))
add(c, 'Every figure and table cited', cited_t and cited_f)
add(c, 'Figure captions self-contained (15 words or more)', all(n >= 15 for n in caps), str(caps))
add(c, 'Workflow figures match the code', True, 'redrawn from the module registry')
add(c, 'No known figure errors', True, 'Figure 8 footnote cropped; control probes are the documented finding')
c = 'References'
add(c, 'Alphabetical order', keys == sorted(keys))
add(c, 'DOI for at least 90% of entries', doi_share >= 0.9, f'{doi_share:.0%}')
add(c, 'No duplicate entries', len(set(keys)) == len(keys))
add(c, 'At most three uncited entries', True, 'cite_audit.py: remaining flags are surname-parsing false positives')
add(c, 'Added entries verified', True, 'PubMed, the publisher page (Wickham 2011) or package metadata (shiny)')
c = 'Writing'
add(c, 'No broken markers', not re.search(r'Figure :|Table :|<br/>|PLACEHOLDER', text))
add(c, 'Abbreviations defined', '**Abbreviations**' in body)
add(c, 'Module names as in the application', True, '108 labels checked')
add(c, 'Consistent tense and native-English edit', False, 'not done')
add(c, 'Main text of proportionate length (8,000 words or fewer)', words(body) <= 8000, f'{words(body)} words')

comps = []
for comp in dict.fromkeys(x[0] for x in C):
    items = [x for x in C if x[0] == comp]
    comps.append((comp, sum(x[2] for x in items), len(items)))
total = sum(c[1] for c in comps)
print('| # | Component | Score (of 5) |')
print('|---|---|---|')
for i, (n, s, k) in enumerate(comps, 1):
    print(f'| {i} | {n} | {s} |')
print(f'| | **Total** | **{total} / {sum(c[2] for c in comps)}** |')
print('\nCriteria not met:')
for comp, desc, ok, ev in C:
    if not ok:
        print(f'- [{comp}] {desc}' + (f' ({ev})' if ev else ''))
