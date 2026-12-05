import sys
DOC=sys.argv[1]
src=open('edit_doc.py',encoding='utf8').read().split("# ---------------------------------------------------------------- 1.")[0]
src=src.replace('DOC = sys.argv[1] if len(sys.argv) > 1 else "rev/word/document.xml"', f'DOC = "{DOC}"').replace('BLUE = "0000FF"','BLUE = "008000"')
exec(compile(src,"helpers","exec"))
# Priority 1: Scope of the claims (reviewer's suggested wording)
replace_in_para("This chapter claims that ArthOMix integrates the analyses detailed in the Implementation section",
  "and that the safeguards against overly optimistic estimates exist and behave as the tests describe. It does not assert that the biomarkers",
  "and that the automated tests evaluate the implemented analytical workflows and selected safeguards against overly optimistic performance estimates. "
  "The latest full test run passed the three previously failing transcriptomics hold-out leakage checks, but four other test blocks remained unresolved; "
  "accordingly, the chapter does not claim that every workflow or safeguard has been fully verified. It does not assert that the biomarkers")
# Priority 2: MR terminology in Future work
replace_in_para("Incorporate sex-stratified GWAS and QTL summary statistics", "so the MR tabs estimate sex-specific causal effects.",
  "so that the MR tabs can provide sex-specific MR estimates rather than estimates from sex-combined instruments.")
# Priority 3: sex terminology sweep
replace_in_para("Incorporate sex-stratified GWAS and QTL summary statistics", "Build sex-specific co-expression networks.", "Build sex-stratified co-expression networks.")
replace_in_para("a combined interface for single-omics and multi-omics analysis has not yet been developed", "In terms of sex-specific studies,", "In terms of sex-aware analysis,")
# Priority 3: ArthOChat prose
a="ArthOMix also includes an optional assistant, ArthOChat"
replace_in_para(a, "After each answer is written, the question is checked if it refers to sub-modules without results, and sample and patient names are not added to the context to be sent to the model. We limit the usage to 40 turns and 5 assistant-triggered analysis runs per session. All answers are model output and must be compared to the tables that summarise the results, and our evaluation on synthetic data using only a local model is reported in Appendix A.",
  "After each answer is written, it is checked for references to sub-modules that have no results, and sample and patient identifiers are removed from the context before it is sent to the model. Use is limited to 40 turns and 5 assistant-triggered analysis runs per session. All answers are model output and must be compared with the tables that summarise the results; an evaluation on synthetic data, using only a local model, is reported in Appendix A.")
replace_in_para(a, "otherwise, a hosted Qwen3-8B model through Hugging Face; and otherwise, a local qwen3:8b model through Ollama",
  "otherwise a hosted Qwen3-8B model through Hugging Face, or failing that a local qwen3:8b model through Ollama")
open(DOC,"w",encoding="utf8").write(xml)
print("\n".join(log))
