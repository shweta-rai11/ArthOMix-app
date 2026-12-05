import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9})

def box(ax, x, y, w, h, text, fc="#F4F6F8", ec="#333333", fs=8.5, bold=False, lw=1.0):
    p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.02", fc=fc, ec=ec, lw=lw)
    ax.add_patch(p)
    ax.text(x+w/2, y+h/2, text, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else "normal", wrap=True)

def arrow(ax, x1, y1, x2, y2, color="#333333", lw=1.2, style="-|>"):
    a = FancyArrowPatch((x1,y1),(x2,y2), arrowstyle=style, mutation_scale=12, color=color, lw=lw, shrinkA=2, shrinkB=2)
    ax.add_patch(a)

# ---------- Figure 4.1 Study design ----------
fig, ax = plt.subplots(figsize=(14, 9))
ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")

# Column headers
ax.text(25, 97, "Cross-omics susceptibility analysis\n(unpaired case–control cohorts)", ha="center", va="top", fontsize=11, fontweight="bold")
ax.text(75, 97, "Paired multi-omics treatment-response analysis\n(one cohort, same patients on both platforms)", ha="center", va="top", fontsize=11, fontweight="bold")
ax.plot([50,50],[2,90], ls="--", color="#999999", lw=1)

# Left column
box(ax, 3, 78, 20, 9, "Chapter 2 transcriptomics\nGSE93272 + GSE110169\nwhole blood, n = 257\n(train 183: F 145 / M 38)", fc="#E8F1FB", fs=7.4)
box(ax, 27, 78, 20, 9, "Chapter 3 methylomics\nGSE42861, 450K\nwhole blood, n = 687\n(F 491 / M 196)", fc="#FDEBD3", fs=7.4)
box(ax, 3, 64, 20, 9, "DEG (limma)\nco-expression module (WGCNA)\neQTL Mendelian randomisation\ncolocalisation", fc="#E8F1FB", fs=7.0)
box(ax, 27, 64, 20, 9, "DMR (DMRcate, SVA/bacon)\nco-methylation module (WGCNA)\nmQTL Mendelian randomisation\n+ Steiger direction", fc="#FDEBD3", fs=7.0)
arrow(ax, 13, 78, 13, 73); arrow(ax, 37, 78, 37, 73)
box(ax, 8, 50, 34, 9, "Gene-level harmonisation, per sex\nHGNC symbols; every CpG → every annotated gene\nshared universe = 14,885 genes", fc="#EEEEEE", fs=7.8)
arrow(ax, 13, 64, 20, 59); arrow(ax, 37, 64, 30, 59)
box(ax, 8, 36, 34, 9, "Five pre-specified tests (one BH family):\noverlap · network · causal-gene · direction · sign\n+ evidence grading (core / supported)", fc="#EEEEEE", fs=7.8)
arrow(ax, 25, 50, 25, 45)
box(ax, 8, 22, 34, 9, "39 cross-omics susceptibility genes\n(33 women, 27 men, 21 shared; 20 in MHC)\ncomposition robustness; sex × disease test", fc="#DFF3E3", bold=True, fs=7.8)
arrow(ax, 25, 36, 25, 31)
box(ax, 8, 8, 34, 9, "Verdict: sex-stratified, not sex-specific\n(0 of 39 genes with corrected interaction FDR < 0.05)", fc="#DFF3E3", fs=7.8)
arrow(ax, 25, 22, 25, 17)

# Right column
box(ax, 53, 78, 44, 10, "Tao et al. 2021 cohort (GSE138747)\nPBMC RNA-seq (GSE138746) + EPIC methylation (GSE138653)\n80 anti-TNF-naive RA patients; 79 with both layers (F 56 / M 23)\nadalimumab 38 / etanercept 42; 6-month EULAR response", fc="#EFE6F7", fs=8)
box(ax, 53, 64, 21, 9, "Cross-platform matching\n(4 checks, 0 disagreements)\nRNA-seq: filterByExpr, TMM, log-CPM\nEPIC: detection-p QC, M-values", fc="#EEEEEE", fs=7.0)
box(ax, 76, 64, 21, 9, "EpiDISH cell fractions\n→ 2 principal components\ncovariates: drug, age,\ncell PC1, cell PC2", fc="#EEEEEE", fs=7.0)
arrow(ax, 63, 78, 63, 73); arrow(ax, 86, 78, 86, 73)
box(ax, 53, 50, 21, 9, "Genome-wide screen (limma)\n+ leakage-safe nested-CV\nbenchmark (5 × 10; elastic net)", fc="#EEEEEE", fs=7.0)
box(ax, 76, 50, 21, 9, "Stratified supervised integration\nDIABLO · SNF · random forest\nLOOCV within sex × drug", fc="#EEEEEE", fs=7.0)
arrow(ax, 63, 64, 63, 59); arrow(ax, 86, 64, 86, 59)
box(ax, 53, 36, 21, 9, "Fixed 39-gene panel vs response\nper-gene limma, roast/camera,\n1,000-permutation FWER", fc="#DFF3E3", fs=7.0, bold=True)
box(ax, 76, 36, 21, 9, "Four integration families on\nthe same 37-gene block: DIABLO,\nblock-PLS-DA, SNF, MOFA+", fc="#DFF3E3", fs=7.0, bold=True)
arrow(ax, 63, 50, 63, 45); arrow(ax, 86, 50, 86, 45)
box(ax, 53, 22, 21, 9, "Expression–methylation\ncoupling (partial Spearman)\n+ two-layer screen", fc="#DFF3E3", fs=7.0)
box(ax, 76, 22, 21, 9, "Sex × response interaction\n(pooled model, permutation-\ncalibrated); candidate triangulation", fc="#EEEEEE", fs=7.0)
arrow(ax, 63, 36, 63, 31); arrow(ax, 86, 36, 86, 31)
box(ax, 53, 8, 44, 9, "Replication: CD14+ and CD4+ compartments (same patients, permutation null)\nand external cohort GSE15258 (whole blood, expression only, n = 74)", fc="#EEEEEE", fs=7.4)
arrow(ax, 63, 22, 63, 17); arrow(ax, 86, 22, 86, 17)

# cross-links
arrow(ax, 42, 26.5, 53, 40.5, color="#B03A2E", lw=1.6)
ax.text(47.5, 33.0, "39 genes carried\nforward as a fixed\nhypothesis-driven panel", ha="center", va="center", fontsize=6.8, color="#B03A2E", bbox=dict(fc="white", ec="none", pad=1))
arrow(ax, 53, 26.5, 42, 12.5, color="#1F618D", lw=1.6, style="-|>")
ax.text(47.5, 19.0, "response-cohort genes\ncross-referenced to\ncausal evidence", ha="center", va="center", fontsize=6.8, color="#1F618D", bbox=dict(fc="white", ec="none", pad=1))

fig.savefig("Figure4_1_study_design.png", dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)

# ---------- Figure 4.2 Evidence funnel ----------
fig, ax = plt.subplots(figsize=(11, 8.5))
ax.set_xlim(0,100); ax.set_ylim(0,100); ax.axis("off")
levels = [
 ("Shared universe: genes measured on both platforms", "14,885 per sex", 90, 98, "#EEEEEE"),
 ("Differentially expressed in RA (FDR < 0.05, |log2FC| > 0.1)", "women 4,888 · men 5,545", 78, 86, "#E8F1FB"),
 ("Carrying a differentially methylated region (region FDR < 0.05)", "women 2,009 · men 1,884", 66, 74, "#FDEBD3"),
 ("Overlap: DEG and DMR in the same gene", "women 744 · men 799  (OR 1.24 / 1.28; BH p 1.6e-4 / 1.5e-5)", 54, 62, "#DDEBD4"),
 ("Network co-membership (co-expression and co-methylation candidates)", "women 93 · men 91  (not significant after correction)", 42, 50, "#F5F5DC"),
 ("Supported cross-omics genes: causal in one layer + DEG + DMR, or causal in both layers", "women 26 · men 22", 30, 38, "#C9E4CA"),
 ("Core cross-omics genes: causal in both layers + DEG + DMR", "women 7 · men 5  (11 unique)", 18, 26, "#9FD3A5"),
 ("Cross-omics susceptibility panel (core + supported)", "39 unique genes: 33 women, 27 men, 21 shared; 20 in extended MHC", 4, 14, "#6FBF73"),
]
widths = [96, 88, 80, 72, 66, 70, 56, 70]
for (lab, num, y0, y1, fc), w in zip(levels, widths):
    x0 = 50 - w/2
    box(ax, x0, y0, w, y1-y0, lab + "\n" + num, fc=fc, fs=8.8, bold=(fc in ("#9FD3A5","#6FBF73")))
for i in range(len(levels)-1):
    y_top = levels[i][2]; y_next = levels[i+1][3]
    arrow(ax, 50, y_top, 50, y_next)
fig.savefig("Figure4_2_evidence_funnel.png", dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)

# ---------- Figure 4.3 Three distinct integration claims ----------
fig, ax = plt.subplots(figsize=(10, 4.2))
ax.set_xlim(0,100); ax.set_ylim(0,100); ax.axis("off")
cols = [("Convergence", "Same genes carry evidence\nin both layers", "Testable with UNPAIRED cohorts\n(gene-level summary statistics)", "Result: supported\n(overlap test, both sexes)", "#DDEBD4"),
        ("Coupling", "Within a patient, a gene's\nmethylation covaries with its\nown expression (eQTM)", "Requires PAIRED data;\nsays nothing about disease\nor response by itself", "Result: supported for\nIKZF3, HLA-DRB1, LAX1,\nVARS2, AIF1", "#DDEBD4"),
        ("Joint prediction", "A model using both layers\npredicts an outcome", "Requires PAIRED data, an\noutcome, and leakage-safe\nevaluation", "Result: not supported\n(response; nine methods)", "#F9E0DD")]
for i,(t,d,r,res,fc) in enumerate(cols):
    x = 3 + i*32.5
    box(ax, x, 74, 30, 20, t, fc="#EEEEEE", fs=11, bold=True)
    box(ax, x, 46, 30, 24, d, fc="#FFFFFF", fs=8.4)
    box(ax, x, 22, 30, 20, r, fc="#FFFFFF", fs=8.0)
    box(ax, x, 2, 30, 16, res, fc=fc, fs=8.4, bold=True)
fig.savefig("Figure4_3_three_claims.png", dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
print("done")
