# Corrected schematics for Figure 4.1 (design of the chapter) and Figure 4.2
# (reduction of the gene universe). Drawing only: every number is taken from
# the chapter text and Tables 4.1 and 4.5; no analysis is run here.
# Wording follows the chapter (biomarker genes, discovery cohorts, response
# cohort, Mendelian randomisation support, Tier 1 / Tier 2).
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

OUT1 = sys.argv[1] if len(sys.argv) > 1 else "Figure_4.1__study_design_corrected.png"
OUT2 = sys.argv[2] if len(sys.argv) > 2 else "Figure_4.2__evidence_funnel_corrected.png"

plt.rcParams.update({"font.family": "Times New Roman", "font.size": 10,
                     "mathtext.fontset": "custom", "mathtext.rm": "Times New Roman"})
EDGE = "#12303F"

def box(ax, x, y, w, h, text, fc="white", fs=9.5, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.0,rounding_size=1.2",
                                fc=fc, ec=EDGE, lw=1.3))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs,
            fontweight="bold" if bold else "normal", linespacing=1.25)

def arrow(ax, x1, y1, x2, y2, color=EDGE, lw=1.3):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=13,
                                 color=color, lw=lw, shrinkA=0, shrinkB=0))

# ---------------- Figure 4.1 ----------------
fig, ax = plt.subplots(figsize=(13.5, 9.6))
ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
ax.text(23.5, 98.5, "Cross-omics analysis\n(discovery cohorts, whole blood, cases and controls)",
        ha="center", va="top", fontsize=11.5, fontweight="bold")
ax.text(74.5, 98.5, "Treatment-response analysis\n(response cohort, both layers from the same patients)",
        ha="center", va="top", fontsize=11.5, fontweight="bold")
ax.plot([48.5, 48.5], [1, 91], ls=(0, (6, 4)), color=EDGE, lw=1.2)

H = 10.5
ys = [79, 64.5, 50, 35.5, 21, 6.5]          # bottom edge of each row

# left column
box(ax, 1, ys[0], 21.5, H, "Expression, whole blood\n257 individuals\n(training partition 183:\n145 women, 38 men)", fs=9)
box(ax, 24.5, ys[0], 21.5, H, "Methylation, whole blood\n687 individuals\n(491 women, 196 men)", fs=9)
box(ax, 1, ys[1], 21.5, H, "Differential expression (limma)\nCo-expression modules (WGCNA)\neQTL Mendelian randomisation\nand colocalisation", fs=8.6)
box(ax, 24.5, ys[1], 21.5, H, "Differentially methylated regions\n(DMRcate)\nCo-methylation modules (WGCNA)\nmQTL Mendelian randomisation", fs=8.6)
box(ax, 5, ys[2], 37, H, "Gene-level harmonisation within each sex\nCpGs assigned to their annotated genes\nAnalysis universe: 14,885 genes", fs=9.3)
box(ax, 5, ys[3], 37, H, "Five formal tests: overlap, network convergence,\nMendelian randomisation enrichment, direction, sign agreement\nEvidence tiers (Tier 1 and Tier 2)", fs=9.0)
box(ax, 5, ys[4], 37, H, "39 cross-omics biomarker genes\n(33 in women, 27 in men, 21 shared;\n20 in the extended MHC)", fs=9.6, bold=True, fc="#EAF3EC")
box(ax, 5, ys[5], 37, H, "Robustness to cell composition\nSex-by-disease interaction in expression\nReplication in held-out individuals", fs=9.3)
arrow(ax, 11.75, ys[0], 11.75, ys[1] + H); arrow(ax, 35.25, ys[0], 35.25, ys[1] + H)
arrow(ax, 11.75, ys[1], 17, ys[2] + H); arrow(ax, 35.25, ys[1], 30, ys[2] + H)
for i in (2, 3, 4):
    arrow(ax, 23.5, ys[i], 23.5, ys[i + 1] + H)

# right column
box(ax, 51, ys[0], 48, H, "RNA sequencing and EPIC methylation array, mononuclear cells\n80 patients with RA, sampled before anti-TNF therapy; 79 with both layers\n(56 women, 23 men); adalimumab 38, etanercept 42\nEULAR response at six months", fs=9)
box(ax, 51, ys[1], 23, H, "RNA sequencing: low-count filter,\nTMM normalisation, log counts per million\nMethylation: detection p-value\nfiltering, M-values", fs=8.4)
box(ax, 76, ys[1], 23, H, "Cell-type fractions (EpiDISH)\nFirst two principal components\nused as covariates", fs=8.8)
box(ax, 51, ys[2], 23, H, "Genome-wide univariate screen\n(limma)\nElastic-net benchmark", fs=8.8)
box(ax, 76, ys[2], 23, H, "Joint models within sex and drug:\nDIABLO, similarity network fusion,\nrandom forest", fs=8.8)
box(ax, 51, ys[3], 23, H, "39 biomarker genes\nagainst response\n(gene-level and set-level tests)", fs=9.0, bold=True, fc="#EAF3EC")
box(ax, 76, ys[3], 23, H, "Multivariate models on the\nbiomarker panel (37 genes, 971 CpGs):\nDIABLO, elastic net, similarity\nnetwork fusion, MOFA+", fs=8.6, bold=True, fc="#EAF3EC")
box(ax, 51, ys[4], 23, H, "Coupling between methylation\nand expression", fs=9.0, fc="#EAF3EC")
box(ax, 76, ys[4], 23, H, "Sex-by-response interaction\nTriangulation of candidate\nresponse genes", fs=8.8)
box(ax, 51, ys[5], 48, H, "Replication: sorted monocytes and CD4-positive T cells of the same patients,\nand the external cohort (whole blood, expression only, 74 patients)", fs=9)
for x in (62.5, 87.5):
    for i in range(5):
        arrow(ax, x, ys[i], x, ys[i + 1] + H)

# link between the two analyses
arrow(ax, 42, ys[4] + H / 2, 51, ys[3] + H / 2, color="#B03A2E", lw=1.8)
ax.text(46.6, ys[4] + H + 5.6, "biomarker\ngenes carried\nforward", ha="center", va="center", fontsize=8.6,
        color="#B03A2E", bbox=dict(fc="white", ec="none", pad=1.5))

fig.savefig(OUT1, dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)

# ---------------- Figure 4.2 ----------------
fig, ax = plt.subplots(figsize=(11, 9.6))
ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
levels = [
    ("Genes measured on both platforms (analysis universe)", "14,885 in each sex", 96, "white"),
    ("Differentially expressed in RA (FDR < 0.05, |log$_2$ fold change| > 0.1)", "women 4,888; men 5,545", 88, "#EEF3F8"),
    ("Carrying a differentially methylated region (region-level FDR < 0.05)", "women 2,009; men 1,884", 80, "#FBF1E4"),
    ("Differentially expressed and carrying a differentially methylated region",
     "women 744; men 799 (unadjusted OR 1.24 and 1.28; BH p 1.6 × 10$^{-4}$ and 1.5 × 10$^{-5}$)", 84, "#EEF3F8"),
    ("Co-expression candidate and co-methylation candidate (network convergence)",
     "women 93; men 91 (not significant after correction)", 76, "white"),
    ("Tier 2: Mendelian randomisation support in both layers, or in one layer\nwith differential expression and a differentially methylated region",
     "women 26; men 22", 80, "#EAF3EC"),
    ("Tier 1: Mendelian randomisation support in both layers, with differential\nexpression and a differentially methylated region",
     "women 7; men 5 (11 unique genes)", 72, "#D5E9D8"),
    ("39 cross-omics biomarker genes (Tier 1 or Tier 2 in at least one sex)",
     "33 in women, 27 in men, 21 shared; 20 in the extended MHC", 84, "#BFDFC4"),
]
heights = [8.5, 8.5, 8.5, 8.5, 8.5, 11, 11, 9.5]
gap = 3.4
y = 99
tops, bots = [], []
for (lab, num, w, fc), h in zip(levels, heights):
    y0 = y - h
    box(ax, 50 - w / 2, y0, w, h, lab + "\n" + num, fc=fc, fs=10.3, bold=(fc == "#BFDFC4"))
    tops.append(y); bots.append(y0)
    y = y0 - gap
for i in range(len(levels) - 1):
    arrow(ax, 50, bots[i], 50, tops[i + 1])
fig.savefig(OUT2, dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
print("done")
