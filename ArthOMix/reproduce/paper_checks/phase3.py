import os,sys
DOC=sys.argv[1]
src=open('edit_doc.py',encoding='utf8').read().split("# ---------------------------------------------------------------- 1.")[0]
src=src.replace('DOC = sys.argv[1] if len(sys.argv) > 1 else "rev/word/document.xml"', f'DOC = "{DOC}"')
exec(compile(src,"helpers","exec"))
replace_in_para("The Soft Power tab enables users", "check plot. (Langfelder et al., 2008).", "check plot (Langfelder et al., 2008).")
replace_in_para("aggregating the held-out predictions into a single performance score", "Collectively, these four tabs guide users through the validation process,", "Collectively, these four tabs guide users through a refitted-panel evaluation,")
replace_in_para("aggregating the held-out predictions into a single performance score", "enabling independent examination of validation results for each sex", "enabling independent examination of replication results for each sex")
replace_in_para("Cross-Ancestry MR Replication&quot; module assesses", " Together, these four tabs guide users through a refitted-panel evaluation, starting from the gene level and progressing to the whole panel and ultimately comparing its performance across tissues.", "")
replace_in_para("Rheumatoid arthritis (RA) is a chronic", "specialized tools", "specialised tools")
replace_in_para("Operating System: Platform-independent", "License: MIT.", "Licence: MIT.")
open(DOC,"w",encoding="utf8").write(xml)
print("\n".join(log))
