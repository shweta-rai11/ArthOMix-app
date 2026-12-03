# ArthOMix case studies 2 to 4

Full description of the three additional case studies (Methylomics, Cross-Omics and Multi-Omics). Case study 1 (Transcriptomics) is the first tutorial in [USER_GUIDE.md](USER_GUIDE.md). Input files and scripts are in `reproduce/case_studies/`.

*Table B.1: Datasets used in the case studies.*

| Case study | Module | Dataset | Tissue / cells | Platform | Samples | Design |
|---|---|---|---|---|---|---|
| 1 | Transcriptomics | GSE55457 (Woetzel et al., 2014) | synovial tissue | Affymetrix HG-U133A (GPL96) | 23 | 13 RA, 10 controls; 12 female, 11 male |
| 2 | Methylomics | GSE71841 (Guo et al., 2017) | CD4+ T cells | Illumina 450K | 24 | 12 RA, 12 controls; 18 female, 6 male |
| 3 | Cross-Omics | result tables of case studies 1 and 2 | – | – | no shared individuals | – |
| 4 | Multi-Omics | GSE117931 (Zhu et al., 2018) | PBMC | RNA-seq + methylation array | 37 | 18 systemic sclerosis, 19 controls; 25 female, 12 male; matched |

*Table B.2: Summary of the four case studies. Primary results are the values displayed by the application; † marks sensitivity analyses run only with the scripts in the path reproduce/case_studies.*

| Case study | Samples | Evaluation design | Primary result | Sensitivity analysis | Interpretation |
|---|---|---|---|---|---|
| Transcriptomics, GSE55457 synovium | 23 (13 RA, 10 controls; 12 women, 11 men) | limma; unadjusted, sex-adjusted and sex-stratified contrasts | 1,217 genes unadjusted; 257 with sex as a covariate; the female-only model was refused (2 controls); 22 genes in men | probe-level analysis without the annotation file: 2,319 and 821; matrix declared as already log-transformed: 1,481 unadjusted (329 sex-adjusted) | sex confounds the unadjusted contrast |
| Methylomics, GSE71841 CD4+ T cells | 24 (12 RA, 12 controls; 9 women and 3 men per group) | SVA tab: limma with surrogate variables and bacon; DMP tab: plain limma | 268 CpGs at FDR < 0.05 with adjustment (131 hyper-, 137 hypomethylated); 0 without | random seeds 1-5 and 1234 gave the same 268 CpGs | the result depends on the analytical choice |
| Cross-Omics, result tables of case studies transcriptomics and methylomics | two independent cohorts; 22,525 genes analysed | live session results; default thresholds; mean and smallest-FDR CpG aggregation | 1 integrated gene with the sex-adjusted expression run (TRAT1 or FKBP5 depending on aggregation); 12 or 6 with the unadjusted run | CpG aggregation (mean or smallest-FDR CpG); unadjusted expression run (12 or 6 integrated genes); expected overlap under independence 0.9-1.3 (sex-adjusted) and 3.9-5.7 (unadjusted) | convergence no greater than chance once sex is adjusted for |
| Multi-Omics, GSE117931 PBMC | 37 matched (18 systemic sclerosis, 19 controls; 25 women, 12 men) | DIABLO; 5-fold cross-validation x 5 repeats on 31 training samples; sealed hold-out of 6 | out-of-fold AUROC 0.908 (0.81-1.00); hold-out AUROC 0.667 (0.01-1.00), 'not distinguishable from chance' | manual two-component model†; Mersenne-Twister random-number path (hold-out 0.78) | generalisation not shown; the hold-out is too small to decide |

## Case study 2: an analytical decision changes the methylation result (methylomics)

GSE71841 contains CD4+ T cells from 12 patients with RA and 12 controls on the Illumina 450K array (485,577 probes). The beta-value matrix and sample sheet were loaded with 'Upload your own data', 'Dataset type' set to 450K (the default is EPIC) and 'Input scale' left at beta values. The application detected the sample, group, sex and batch (dataset) columns, and the Dataset page reports 'Loaded 485,577 probes across 24 samples'. The cohort composition card shows 9 women and 3 men in each group so sex is balanced and cannot confound the contrast. Differential Methylation (DMPs) page: DMP tab (plain limma, default: FDR 0.05, |Δβ| 0, minimum valid 80%, no SNP filter, no covariates) has 485,577 CpGs tested, genomic inflation factor λ = 0.58, 0 significant CpGs, and the note 'Type I/II probe-design bias detected (KS = 0.363)'.

The SVA tab ('Run SVA-adjusted Analysis' with the same defaults) estimated 2 surrogate variables (model Methylation ~ group + 2 surrogate variable(s)) and limma moderated t-test with bacon correction. The genomic inflation factor before bacon was 0.74, the bacon inflation 0.85 and the bacon bias -0.119; 268 of 485,577 CpGs were significant at bacon-corrected FDR < 0.05, 131 hypermethylated and 137 hypomethylated in RA (Figure B.1). The most significant CpG is cg14075454 for HLA-DRB1 (mean β 0.67 in controls and 0.80 in RA, Δβ = 0.13, FDR 2.2 × 10⁻⁷). It is followed by cg16320888, cg21610221, cg14422446 for STOX2 and cg15654485 for HLA-DRB6. Of the 268 CpGs, 218, 129 and 59 have |Δβ| ≥ 0.02, 0.05 and 0.10. In the script, seeds 1–5 and 1234 give the same 268 CpGs. The same data give 0 or 268 differentially methylated positions depending on surrogate variables and bacon correction. Without an independent reference, the comparison shows the dependence, but not which result is correct, and both tabs should be reported.

![cs figure 1](figures/cs_1.png)

*Figure B.1: SVA tab of the Differential Methylation (DMPs) page for GSE71841 as shown by the application: 2 surrogate variables, genomic inflation factor before bacon 0.74, bacon inflation 0.85 and bias -0.119 and 268 significant CpGs (131 hypermethylated, 137 hypomethylated) among 485,577 tested; quantile-quantile plot and volcano plot (Δβ vs. -log10 p) are the application's own.*

## Case study 3: apparent convergence in cross-omics needs a chance baseline (cross-omics module)

The Cross-Omics module contains the result tables and does not require the same people in both layers in the same session. In this session, the Expression and Methylation sub-module was opened, 'Use live Transcriptomics/Methylomics session results' was chosen, the differential expression run was selected from the list (the list defaults to the most recent run, so this run must be chosen deliberately) and 'Use live results' was pressed. Here the methylation layer is always the latest DMP run of the session and here we use the SVA tab result of case study 2. Next, we set the default thresholds (|log2 fold-change| ≥ 0.585, |Δβ| ≥ 0.02, FDR < 0.05 in each layer) and ran the integration with both the mean (the default) and the smallest-FDR CpG aggregation. The validation panel reports 14,295 genes in the expression table, 365,860 annotated CpG records in the methylation table, 11,765 transcriptomic genes with methylation annotation and gene-identifier harmonisation with 18,401 exact and 2,643 alias-resolved symbols (2,001 matched, 106 ambiguous). The summary cards report 22,525 genes.

With the sex-adjusted expression run, the cards show 233 significant DEGs, 106 (mean) or 118 (smallest-FDR) significant DMGs and 1 integrated gene: TRAT1 (category Hypo + Up with evidence level 'Moderate candidate') with mean aggregation and FKBP5 (Hypo + Down with evidence level 'Discordant') with smallest-FDR aggregation (Figure B.2). With the unadjusted expression run, the cards show 1,051 significant DEGs and 12 (mean) or 6 (smallest-FDR) integrated genes and HLA-DQA1 among them (Table B.3). No gene is at the 'Strong candidate' evidence level because the sample-level correlation that this level requires cannot be computed when the samples are not matched. The application does not compute a chance baseline. Based on the integration table, 12,345 of the 22,525 genes have a result in both layers. Among them, 195 genes are significant in expression with sex-adjusted run and 56 (mean) or 81 (smallest-FDR) in methylation, so 0.9 or 1.3 genes would be expected in both layers under independence, compared to 1. With the unadjusted run, 861 genes are significant in expression among the shared genes, and 3.9 (mean) or 5.7 (smallest-FDR) would be expected against the 12 and 6 observed; the excess over chance seen with mean aggregation disappears when sex is adjusted for. The observed overlap therefore does not provide evidence beyond the independence-based expectation once sex is adjusted for.

Two practical points follow. First, the aggregation of several CpGs to one gene changes the number of significant methylation genes (106 vs 118) as well as the identity of the convergent gene. Second, the application does not compute a chance baseline, so the expected overlap under independence has to be computed outside it, as above.

*Table B.3: Genes significant in both layers (summary cards of the Expression and Methylation sub-module; default thresholds). The values for the significant DEGs, DMGs and integrated genes are the summary-card values. The expected number of integrated genes under independence is computed from the 12,345 genes with a result in both layers (195 or 861 significant in expression; 56 or 81 in methylation).*

| Expression run | CpG-to-gene aggregation | Significant DEGs | Significant DMGs | Integrated genes (expected) | Genes |
|---|---|---|---|---|---|
| Sex-adjusted (RA vs HC + sex) | mean (default) | 233 | 106 | 1 (0.9) | TRAT1 |
| Sex-adjusted (RA vs HC + sex) | smallest-FDR CpG | 233 | 118 | 1 (1.3) | FKBP5 |
| Unadjusted (RA vs HC) | mean (default) | 1,051 | 106 | 12 (3.9) | ADAM28, ADORA2A, CD2, CD3D, DENND2D, FASLG, FUT4, GZMK, HLA-DQA1, TARP, TRAT1, ZNF562 |
| Unadjusted (RA vs HC) | smallest-FDR CpG | 1,051 | 118 | 6 (5.7) | ADORA2A, ARHGEF3, BHLHE40, FKBP5, HLA-DQA1, SOCS3 |

![cs figure 2](figures/cs_2.png)

*Figure B.2: Expression and Methylation sub-module of the Cross-Omics module for sex-adjusted expression run of case study 1 and the SVA-tab methylation result of case study 2 with smallest-FDR CpG aggregation, as shown by the application: validation checklist, summary cards (22,525 genes analysed, 233 significant DEGs, 118 significant DMGs, 1 integrated gene, Hypo + Down) and the quadrant plot of gene-level Δβ against log2 fold-change; the single coloured point is FKBP5.*

## Case study 4: high cross-validated performance does not always generalise in a non-RA multi-omics cohort (multi-omics)

To evaluate the behaviour of the multi-omics validation workflow in a non-RA cohort, the systemic sclerosis (SSc) dataset GSE117931 was used. In Biomarker Discovery, the outcome variable must be 'group' (the selector defaults to the first metadata column, 'sample'). The data check reports 37 samples × 5,000 features per block (the default variance-ranked cap) and 'DIABLO eligibility: Ready'. The Model tab is left at its defaults; components tuned by perf() with the upper bound of 3, keepX '20,10' per block, the design 0.1, the M-fold validation with 5 folds × 5 repeats, the prediction distance automatic and hold-out fraction 0.2 and random seed 1. The whole process takes about 6 minutes. The Performance tab displays the parameters actually used, 1 component (chosen by perf() on the balanced error rate, max.dist) with keepX 20 | 20, a balanced error rate of 0.235 and an overall error rate of 0.232, and out-of-fold AUROC for NC vs SSc of 0.908 (DeLong 95% CI 0.81-1.00; n = 31, 5 folds × 5 repeats, and pooled out-of-fold predictions with per-fold refits). The cross-validated ROC plot on the same tab, from a single 5-fold pass, is labelled AUC = 0.942. The sealed hold-out box shows that 31 training samples were used for the selection and cross-validation and 6 samples (20% NC 3 and SSc 3) were sealed and scored once with the final model: AUROC 0.667, 95% CI 0.01-1.00, balanced error rate 0.167. The final verdict is 'The confidence interval includes 0.5 - performance is not distinguishable from chance on these samples' (Table B.4, Figure B.3). The signature has 20 transcriptomic and 20 methylomic features.

*Table B.4: DIABLO in GSE117931 (31 training samples; sealed hold-out of 6). The first row is the run in the interface.*

| DIABLO configuration | Components | keepX per block | Out-of-fold AUROC (95% CI), n = 31 | Sealed hold-out AUROC (95% CI), n = 6 | Application verdict on the hold-out |
|---|---|---|---|---|---|
| defaults, interface (components tuned) | 1 | 20 / 20 | 0.908 (0.81–1.00) | 0.667 (0.01–1.00) | not distinguishable from chance |
| Manual two components | 2 | 20,10 / 20,10 | 0.90 (0.79–1.00) | 0.67 (0.01–1.00) | chance |
| defaults, Mersenne-Twister generator | 1 | 20 / 20 | 0.89 (0.76–1.00) | 0.78 (0.29–1.00) | chance |

![cs figure 3](figures/cs_3.png)

*Figure B.3: Performance tab of Biomarker Discovery for GSE117931, as shown by the application. Top: cross-validated ROC curve of the DIABLO classifier (SSc vs NC) from a single 5-fold pass over the 31 training samples (AUC = 0.942). The AUROC table on the same tab, pooled over 5 folds × 5 repeats, gives 0.908 (DeLong 95% CI 0.81–1.00). Bottom: sealed hold-out evaluation of the six samples never used for selection, tuning or cross-validation (AUROC 0.667, 95% CI 0.01–1.00) and balanced error rate 0.167, where the application verdict is that performance is not distinguishable from chance.*
