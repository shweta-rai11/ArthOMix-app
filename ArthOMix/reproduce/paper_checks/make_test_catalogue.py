import csv, re, collections, datetime
S='reproduce/paper_checks/'
rows=list(csv.DictReader(open(S+'test_results_per_test.csv',encoding='utf-8')))
def status(r):
    if r['skipped'] in ('TRUE','True'): return 'skipped'
    if float(r['failed'] or 0)>0 or r['error'] in ('TRUE','True'): return 'FAILED'
    return 'passed'
def mod(f):
    h=re.sub(r'^test-','',f).split('-')[0]
    return {'txn':'Transcriptomics','methyl':'Methylomics','crossomics':'Cross-Omics','multi':'Multi-Omics','arthochat':'ArthOChat'}.get(h,'Application level')
def layer(f):
    b=re.sub(r'^test-|\.R$','',f)
    return 'end-to-end' if b.endswith('e2e') else ('server' if 'server' in b else 'function')
byfile=collections.OrderedDict()
for r in rows: byfile.setdefault(r['file'],[]).append(r)
# ---- full catalogue (supplementary document) ----
order=['Transcriptomics','Methylomics','Cross-Omics','Multi-Omics','ArthOChat','Application level']
out=['# ArthOMix test-case catalogue','',
 'Generated from the recorded run of the full automated suite (2026-10-02, testthat, working tree of commit 2ab54f3 with uncommitted changes; 114 files, 1,151 test blocks). Each entry is one test_that() block, with its title as written in the test file and its result in that run. Layer: **function** = tests one function or a statistical contract; **server** = runs a sub-module in a simulated Shiny session (shiny::testServer); **end-to-end** = drives the whole application in a headless browser (shinytest2).',
 '','Everything in this document is new.','']
tot=collections.Counter()
for m in order:
    files=[f for f in byfile if mod(f)==m]
    n=sum(len(byfile[f]) for f in files); st=collections.Counter(status(r) for f in files for r in byfile[f])
    out+=[f'## {m}',f'{len(files)} files, {n} test blocks: {st["passed"]} passed, {st["FAILED"]} failed, {st["skipped"]} skipped.','']
    for f in files:
        rs=byfile[f]; s=collections.Counter(status(r) for r in rs)
        out+=[f'### {f}',f'Layer: {layer(f)}. Blocks: {len(rs)} (passed {s["passed"]}, failed {s["FAILED"]}, skipped {s["skipped"]}).','']
        for r in rs: out.append(f'- [{status(r)}] {r["test"]}')
        out.append('')
open('Thesis_Test_Case_Catalogue_20261002.md','w',encoding='utf-8').write('\n'.join(out))
print('catalogue lines',len(out), 'words', sum(len(l.split()) for l in out))
# ---- representative table for the paper ----
want=[('Mendelian randomisation','estimate_mr_set() with a single instrument computes the exact Wald'),('Mendelian randomisation','estimate_mr_set() recovers a strong'),('Differential methylation','mod_methyl_lambda_gc() is ~1 for a null'),('Differential methylation regions','recovers the injected region'),('Multi-Omics (DIABLO)','near 0.5 on pure noise'),('Multi-Omics (SNF)','recovers two well-separated planted clusters'),('Multi-Omics (data intake)','completely different, partially overlapping and extra-patient sets fail'),('Transcriptomics (WGCNA)','applies real BH-FDR across the complete module x trait matrix'),('Transcriptomics (Dataset)','fewer than 4 overlapping sample IDs'),('Transcriptomics (Dataset)','count-like data declared'),('Transcriptomics (Dataset)','Reserve removes a sealed set'),('Transcriptomics (Differential Expression)','collapses duplicate feature IDs to their mean'),('Transcriptomics (Feature Selection)',"Feature Selection's live holdout_sample_ids"),('Methylomics (Diagnostic)',"dxm_pick_threshold() 'youden'"),('Methylomics (Feature Selection)',"methyl_fs_validate_frozen() reports a backwards-ranking"),('Methylomics (Colocalisation)','classifies coloc-supported / coloc-refuted / inconclusive'),('Cross-Omics','cx_dedup_by_gene() keeps the duplicate row with the smallest FDR'),('ArthOChat (privacy)','a nested list of raw matrices, per-sample metadata'),('Whole application','a real dataset flows through DGE -> WGCNA'),('Whole application (browser)','the app boots and every top-level module renders'),('Guided workflow (browser)','the guide walks Transcriptomics to a locked design')]
lines=['| Area | Test file | Test case (title as written) | Result |','|---|---|---|---|']
for area,sub in want:
    r=[x for x in rows if sub.lower() in x['test'].lower()][0]
    t=r['test'].replace('|','/'); t=t if len(t)<=175 else t[:172]+'...'
    lines.append(f'| {area} | {r["file"]} | {t} | {status(r)} |')
open(S+'table_representative_tests.md','w',encoding='utf-8').write('\n'.join(lines))
print(len(lines)-2,'rows in Table 10')
