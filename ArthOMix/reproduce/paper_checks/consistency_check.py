"""Check that names quoted in the paper exist in the application code, and that headline counts match."""
import re, glob, os, subprocess, sys
APP='./'
t=open(APP+'thesis_draft_ArthOMix.md',encoding='utf-8').read()
t=re.sub(r'!\[\]\(data:image/png;base64,[A-Za-z0-9+/=]+\)','',t)
t=re.sub(r'<span style="color:green">|</span>','',t)
refs=t.index('**References**'); body=t[:refs]
code=''
for f in glob.glob(APP+'R/**/*.R',recursive=True)+[APP+'ui.R',APP+'server.R',APP+'global.R']:
    code+=open(f,encoding='utf-8',errors='ignore').read()+'\n'
norm=lambda s: re.sub(r'[^a-z0-9 ]','',s.lower().replace('&','and').replace('-',' '))
ncode=norm(code)
quoted=set(re.findall(r'"([^"\n]{4,60})"',body))
skip=re.compile(r'^(NA|N/A|unknown|control|treated|group|sex|Run|Up|Down|Hyper|Hypo|chance|strong candidate)',re.I)
miss=[]
for q in sorted(quoted):
    if skip.match(q) or re.search(r'[=<>≥]|\d{3,}|https?:|\.csv',q): continue
    if norm(q) not in ncode: miss.append(q)
print(f'{len(quoted)} quoted strings; {len(miss)} not found in code (UI labels or free text to inspect):')
for m in miss: print('  -',m)
# headline counts
mi=open(APP+'R/modules_index.R').read()
def n(name): 
    blk=re.search(name+r' <- list\((.*?)\n\)\n',mi,re.S).group(1); return blk.count('list(config')
counts={k:n(k) for k in ['TX_MODULES','MX_MODULES','CX_MODULES','MULTI_MODULES']}
print('registered sub-modules',counts,sum(counts.values()))
tests=glob.glob(APP+'tests/testthat/test-*.R'); blocks=sum(len(re.findall(r'\btest_that\(',open(f,encoding='utf-8').read())) for f in tests)
print('test files',len(tests),'test_that blocks',blocks)
for pat,label in [('40 analysis sub-modules','40'),('114 test files','114'),('1,151','1151')]:
    print(label, 'in paper:', body.count(pat)+t.count(pat))
