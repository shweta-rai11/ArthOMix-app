import re, base64, os
SRC='/Users/swetarai/ArthOMix/ArthOMix/thesis_draft_ArthOMix.md'
OUT='/Users/swetarai/ArthOMix/ArthOMix/thesis_chapter/'
CH='5'   # assumed: the cross-omics chapter in Downloads is Chapter 4 and cites Chapters 2 and 3
raw=open(SRC,encoding='utf-8').read()
imgs=re.findall(r'!\[\]\(data:image/png;base64,([A-Za-z0-9+/=]+)\)',raw)
names=['fig1_overview','fig2_transcriptomics_workflow','fig3_methylomics_workflow','fig4_crossomics_workflow','fig5_ui_home_start','fig6_ui_dataset_tab','fig7_ui_submodule_catalogue','fig8_ui_differential_expression','fig9_ui_diagnostic_model','fig10_ui_multiomics_workspace','fig11_cs1_volcano','fig12_cs2_volcano','fig13_cs3_quadrant','fig14_cs4_roc']
# images appear in document order: overview, tx, mx, cx, cs1..cs4
for n,b in zip(names,imgs): open(OUT+'figures/'+n+'.png','wb').write(base64.b64decode(b))
text=raw
k=iter(names)
text=re.sub(r'!\[\]\(data:image/png;base64,[A-Za-z0-9+/=]+\)',lambda m:'![](figures/'+next(k)+'.png)',text)
# split into blocks at bold-only heading lines
text_h=re.sub(r'^(\*\*.+?\*\*)\s*$',lambda m: re.sub(r'<span style="color:green">|</span>','',m.group(1)),text,flags=re.M)
parts=re.split(r'^\*\*(.+?)\*\*\s*$',text_h,flags=re.M)
pre=parts[0]; secs=[]  # (title, body) in order
for i in range(1,len(parts),2): secs.append((parts[i],parts[i+1].strip('\n')))
def body(title,occ=0):
    c=[b for t,b in secs if t==title]; return c[occ]
def paras(b): return [p for p in b.split('\n\n') if p.strip()]
intro=paras(body('Introduction'))
def find(prefix):
    for p in intro:
        if re.sub(r'<span style="color:green">|</span>','',p).startswith(prefix): return p
    raise KeyError(prefix)
def take(prefixes): return '\n\n'.join(find(p) for p in prefixes)

items=[]   # ('h',level,title) | ('p',text) | ('raw',text)
def H(level,title): items.append(('h',level,title))
def P(t): items.append(('p',t.strip()))
def R(t): items.append(('raw',t))
# ---------------- front matter ----------------
R('**Chapter '+CH+': ArthOMix, an application for sex-stratified single-omics, cross-omics and multi-omics biomarker analysis**\n')
R('**Research question:**\n\nCan the sex-stratified transcriptomic, methylomic, cross-omic and multi-omic analyses of the preceding chapters be made available in a single open application that helps users avoid over-optimistic biomarker estimates, and whose behaviour can be checked against its code and tests?\n')
R('**Sub-questions:**\n\n1. Which design allows transcriptomic and DNA-methylation data to be analysed separately and together, with sex as a design factor throughout?\n2. How does the application guard against over-optimistic estimates of biomarker performance, and what does it refuse to do?\n3. Does the application behave as described? Which behaviours are tested, and which tests currently fail?\n4. What do four case studies on public data show about its behaviour, including where results are negative, inconclusive or not reproducible?\n5. What are the known defects and limits of the version described here?\n')
R('**Objectives:**\n\n1. To describe the architecture and the sub-modules of ArthOMix and how data enter and move between them.\n2. To document the analytical methods, defaults and input checks exactly as implemented in the code.\n3. To evaluate the application with an automated test suite and four case studies, one for each module.\n4. To state the claims that can be made for the application, the threats to their validity and the known defects.\n')
# ---------------- 1 Introduction ----------------
H(2,'Introduction')
H(3,'Web applications and Shiny in bioinformatics')
P(take(['Interactive web applications','Large-scale, high-dimensional','Shiny is a web application framework for R','In order to choose the right tool','But Shiny also has its limitations','Shiny is now widely used']))
H(3,'Existing Shiny applications for omics data')
P(take(['Typically, early applications','Analytical coverage was increased','The focus of more recent technologies','In recent years, methylomics']))
H(3,'Rheumatoid arthritis and sex differences')
P(find('Rheumatoid arthritis (RA) is a chronic'))
P('The preceding chapters analysed RA transcriptomic, DNA-methylation and genetic data separately in women and men (Chapters 2 to 4). ArthOMix is the software that makes those analyses, and their extension to other datasets, available in one place; it does not add a new statistical model to them.')
H(3,'Gap, aim and contributions')
P(find('From the literature'))
tab1=[p for p in intro if p.startswith('| <span style="color:green">Tool')][0]
P('<span style="color:green">Table 1: Shiny applications discussed above, characterised as in their publications, compared with ArthOMix.</span>\n\n'+tab1)
P(find('This gap led')); P(find('The Transcriptomics, Methylomics and Multi-Omics dataset modules')); P(find('The contributions of this work'))
H(3,'Chapter outline')
P('Section '+CH+'.2 describes the design and implementation: the architecture, the four modules and their sub-modules, the assistant, the evidence reports, and the arrangements for reproducibility, provenance and privacy. Section '+CH+'.3 reports four case studies on public data, one per module, and the automated test suite. Section '+CH+'.4 discusses the claims that can and cannot be made, the threats to validity, the known defects and future work, and Section '+CH+'.5 concludes. Section '+CH+'.6 gives the availability and requirements.')
# ---------------- 2 Design and implementation ----------------
H(2,'Design and implementation')
H(3,'Architecture'); P(body('Overall System design and architecture'))
H(3,'Overview of features'); P(body('Features and functionality'))
def section(title,occ=0,level=4,label=None):
    H(level,label or title); b=body(title,occ)
    if b.strip(): P(b)
# Transcriptomics: module level 3; groups level 4; parts level 5
H(3,'Transcriptomics module'); P(body('Transcriptomics module'))
section('Data module',level=4,label='Data')
H(4,'Quality control sub-tabs'); P(body('QC sub-tabs'))
section('Preprocessing and batch correction',level=4)
section('Differential expression',level=4)
section('Network',level=4)
section('Weighted Gene Co-expression Network Analysis (WGCNA)',level=5)
section('Candidate Gene identification',level=5)
section('Genetics',level=4)
section('Mendelian Randomisation (MR)',level=5)
section('Colocalization',0,level=5)
section('Biomarker Modeling',0,level=4)
section('Feature Selection',level=5)
section('Diagnostic model',level=5)
section('Sex-interaction analysis',level=5)
section('Replication',level=4)
section('Cross-Tissue Replication',level=5)
section('Cross-Ancestry MR Replication',level=5)
section('Interpretation',level=4)
section('Functional Enrichment',level=5)
section('Immune deconvolution',level=5)
# Methylomics
H(3,'Methylomics module'); P(body('Methylomics Module'))
section('Data',0,level=4)
section('Quality control',level=4)
section('Normalization',level=4)
section('Cell-type Deconvolution',level=4)
section('Differential methylation (DMPs)',level=4)
section('Differential methylated regions (DMRs)',level=4)
section('Sex Interaction Analysis',level=4)
section('Network',1,level=4)
section('WGCNA (Co-Methylation Network)',level=5)
section('Candidate CpGs (Module-DMR overlap)',level=5)
section('Genetics',1,level=4)
section('Mendelian Randomization (MR)',level=5)
section('Colocalisation',level=5)
section('Biomarker Modeling',1,level=4)
section('Machine Learning (ML) feature selection',level=5)
section('Diagnostic classifier',level=5)
section('Validation',level=5)
H(3,'Cross-omics module'); P(body('Cross-omics Module'))
H(3,'Multi-omics module'); P(body('Multi-omics'))
H(3,'ArthOChat, the assistant'); P(body('ArthOChat'))
H(3,'Biomarker Cards'); P(body('Biomarker card'))
H(3,'User interface and a typical session'); P(body('User interface and a typical session'))
H(3,'Reproducibility, provenance and privacy'); P(body('Reproducibility, provenance and privacy'))
# ---------------- 3 Results ----------------
H(2,'Results')
H(3,'Case studies'); P(body('Case studies'))
for t in ['Case study 1: a sex–disease confound in a synovial transcriptome (Transcriptomics)','Case study 2: surrogate-variable-adjusted differential methylation (Methylomics)','Case study 3: convergence of two independent cohorts (Cross-Omics)','Case study 4: a multi-omics classifier that does not generalise (Multi-Omics)']:
    H(3,t); P(body(t))
H(3,'Agreement with the earlier run'); P(body('Agreement with the earlier run'))
H(3,'Software testing'); P(body('Software testing'))
# ---------------- 4 Discussion ----------------
H(2,'Discussion'); P(body('Discussion'))
H(2,'Conclusion'); P(body('Conclusion'))
H(2,'Availability and requirements'); P(body('Availability and requirements'))
# ---------------- numbering ----------------
cnt=[0,0,0,0,0,0]; lines=[]
for it in items:
    if it[0]=='h':
        _,lv,title=it
        cnt[lv]+=1
        for j in range(lv+1,6): cnt[j]=0
        lab='.'.join([CH]+[str(cnt[j]) for j in range(2,lv+1)])
        # sub-headings of the two omics modules are numbered under their module (levels 4,5)
        lines.append('\n'+'#'*(lv)+f' {lab} {title}\n')
    elif it[0]=='p': lines.append(it[1]+'\n')
    else: lines.append(it[1])
# fix: level numbers 2.. use markdown depth = level (2 -> '##')
chapter='\n'.join(lines)
refs=body('References')
chapter+='\n\n## References\n\n'+refs
abbr=body('Abbreviations')
chapter+='\n\n## Abbreviations used in this chapter\n\n'+abbr+'\n'
chapter=re.sub(r'\b(Figure|Table) (\d+)\b',lambda m:f'{m.group(1)} {CH}.{m.group(2)}',chapter)
G='<span style="color:green">'
note=G+'Assumption: this is Chapter 5, following the cross-omics Chapter 4, which cites Chapters 2 and 3; change the chapter number in the file name and headings if the thesis is ordered differently. Text in green was added or corrected in the audits of 1-2 October 2026; black text is the original draft.'+'</span>\n\n'
chapter=note+chapter
for x,y in [('in this paper','in this chapter'),('This paper claims','This chapter claims'),('described in the Implementation section','described in Section '+CH+'.2'),('of this paper are in','of this chapter are in')]:
    chapter=chapter.replace(x,y)
open(OUT+'ArthOMix_Thesis_Chapter.md','w',encoding='utf-8').write(chapter)
print('words',len(chapter.split()))
print('\n'.join(l for l in chapter.split('\n') if l.startswith('#')))
