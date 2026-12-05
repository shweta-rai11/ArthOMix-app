"""
Presentation (16:9) versions of the 39-gene cross-omics figure.
No titles on the figures (captions go on the slide). Times New Roman, 12-14 pt only.
Slide 1  crossomics_slide1_matrix.png     genes across the x-axis, evidence layers as rows
Slide 2  crossomics_slide2_direction.png  quadrant scatter + direction-pattern counts

Source: ../tables/script_output/CROSS_OMICS_39_BIOMARKERS.csv
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, Patch
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "tables", "script_output", "CROSS_OMICS_39_BIOMARKERS.csv")
OUT1 = os.path.join(HERE, "..", "figures", "Figure_4.4__crossomics_slide1_matrix.png")
OUT2 = os.path.join(HERE, "crossomics_slide2_direction.png")

# Times New Roman for all text; DejaVu Sans only as fallback for the triangle/circle glyphs
plt.rcParams.update({"font.family": ["Times New Roman", "DejaVu Sans"], "font.size": 12,
                     "mathtext.fontset": "custom", "mathtext.rm": "Times New Roman"})
FS, FS_MID, FS_BIG = 12, 13, 14

UP = "#e34948"; DOWN = "#2a78d6"; MIXED = "#898781"; EMPTY = "#eeede9"
INK = "#0b0b0b"; INK2 = "#52514e"; MUTED = "#898781"; GRID = "#e1e0d9"; SURF = "#fcfcfb"
FEM = "#4a3aa7"; MAL = "#008300"
T1C = "#0b0b0b"; T2C = "#a6a49c"
GL_UP, GL_DOWN, GL_MIX = "▲", "▼", "◆"
CO_SUPP, CO_INC, CO_DIST, CO_MHC = "●", "○", "✕", "–"

df = pd.read_csv(SRC)
# For CSNK2B, VPS52 and RPS18 the mQTL_MR columns of CROSS_OMICS_39_BIOMARKERS.csv
# hold the non-significant first-screen estimate; the estimate that gives these
# genes methylation-side support is M_MRext_* in the master table. Use that.
_master = pd.read_csv(os.path.join(HERE, "..", "..", "03_overlap_network_and_direction_tests",
                                   "tables", "script_output", "MASTER_cross_omics_gene_by_sex.csv"),
                      low_memory=False)
_ext = _master[_master["M_MRext_credible"] == True].drop_duplicates("gene").set_index("gene")
for _g in ["CSNK2B", "VPS52", "RPS18"]:
    _i = df.index[df["gene"] == _g]
    df.loc[_i, "mQTL_MR_cpg"] = _ext.loc[_g, "M_MRext_cpg"]
    df.loc[_i, "mQTL_MR_OR"] = _ext.loc[_g, "M_MRext_OR"]
    df.loc[_i, "mQTL_MR_FDR"] = _ext.loc[_g, "M_MRext_FDR"]
df["MHC"] = df["MHC"].astype(str).str.lower().eq("true")
df["_g"] = df["found_in"].map({"both": 0, "female": 1, "male": 2})
df["_t"] = df["best_tier"].map({"T1": 0, "T2": 1})
df["_m"] = df["MHC"].astype(int)
df = df.sort_values(["_g", "_t", "_m", "gene"]).reset_index(drop=True)
n = len(df); assert n == 39

# =====================================================================
# Slide 1: transposed matrix
# =====================================================================
fig = plt.figure(figsize=(13.333, 7.5), facecolor="white")
ax = fig.add_axes([0.01, 0.20, 0.98, 0.79])

rows = [
    ("F_tier", "tier", FEM), ("F_expr", "expression (DEG)", FEM), ("F_meth", "methylation (DMR)", FEM),
    ("M_tier", "tier", MAL), ("M_expr", "expression (DEG)", MAL), ("M_meth", "methylation (DMR)", MAL),
    ("eMR", "eQTL-MR (expr. → RA)", INK), ("mMR", "mQTL-MR (meth. → RA)", INK),
    ("coloc", "colocalisation", INK), ("MHC", "extended MHC", INK),
]
ypos = {}; y = 0.0
for k, _, _ in rows:
    if k in ("M_tier", "eMR"): y -= 0.55
    ypos[k] = y; y -= 1.0
CW, CH = 0.84, 0.82

def cell(x, y, fc, ec="none", lw=1.0):
    ax.add_patch(FancyBboxPatch((x - CW / 2, y - CH / 2), CW, CH, boxstyle="round,pad=0,rounding_size=0.14", fc=fc, ec=ec, lw=lw))

def dir_cell(x, y, d, sig=True):
    if d is None:
        cell(x, y, EMPTY); return
    col = {"up": UP, "down": DOWN, "mixed": MIXED}[d]
    g = {"up": GL_UP, "down": GL_DOWN, "mixed": GL_MIX}[d]
    if sig:
        cell(x, y, col); ax.text(x, y - 0.03, g, ha="center", va="center", fontsize=FS, color="white")
    else:
        cell(x, y, SURF, ec=col, lw=1.6); ax.text(x, y - 0.03, g, ha="center", va="center", fontsize=FS, color=col)

def tier_cell(x, y, t):
    if t in ("T1", "T2"):
        cell(x, y, T1C if t == "T1" else T2C)
        ax.text(x, y, t[1], ha="center", va="center", fontsize=FS, color="white", fontweight="bold")
    else:
        cell(x, y, EMPTY)

def coloc_mark(v):
    if pd.isna(v): return ("", EMPTY, INK)
    v = str(v)
    if v.startswith("MHC"): return (CO_MHC, EMPTY, INK2)
    if v.startswith("COLOCALISED") or v.startswith("SUGGESTIVE"): return (CO_SUPP, "#dfe9d7", INK)
    if v.startswith("INCONCLUSIVE"): return (CO_INC, EMPTY, INK)
    if v.startswith("DISTINCT"): return (CO_DIST, EMPTY, INK2)
    return ("", EMPTY, INK)

meth_map = {"hyper": "up", "hypo": "down", "mixed": "mixed"}
xs = np.arange(n).astype(float)
gap = 0.0
for i in range(n):
    if i > 0 and df.loc[i, "found_in"] != df.loc[i - 1, "found_in"]:
        gap += 0.7
    xs[i] += gap

for i, r in df.iterrows():
    x = xs[i]
    ax.text(x, 0.72, r["gene"], rotation=60, ha="left", va="bottom", fontsize=FS,
            fontweight="bold" if r["best_tier"] == "T1" else "normal", color=INK, rotation_mode="anchor")
    tier_cell(x, ypos["F_tier"], r["tier_female"])
    d = r["DEG_dir_F"]; dir_cell(x, ypos["F_expr"], None if pd.isna(d) else ("up" if d.startswith("Up") else "down"))
    d = r["DMR_dir_F"]; dir_cell(x, ypos["F_meth"], None if pd.isna(d) else meth_map[d])
    tier_cell(x, ypos["M_tier"], r["tier_male"])
    d = r["DEG_dir_M"]; dir_cell(x, ypos["M_expr"], None if pd.isna(d) else ("up" if d.startswith("Up") else "down"))
    d = r["DMR_dir_M"]; dir_cell(x, ypos["M_meth"], None if pd.isna(d) else meth_map[d])
    if pd.isna(r["eQTL_MR_OR"]): dir_cell(x, ypos["eMR"], None)
    else: dir_cell(x, ypos["eMR"], "up" if r["eQTL_MR_OR"] > 1 else "down", r["eQTL_MR_FDR"] < 0.05)
    if pd.isna(r["mQTL_MR_OR"]): dir_cell(x, ypos["mMR"], None)
    else: dir_cell(x, ypos["mMR"], "up" if r["mQTL_MR_OR"] > 1 else "down", r["mQTL_MR_FDR"] < 0.05)
    t, fc, tc = coloc_mark(r["eQTL_coloc_verdict"]); cell(x, ypos["coloc"], fc)
    ax.text(x, ypos["coloc"], t, ha="center", va="center", fontsize=FS, color=tc)
    cell(x, ypos["MHC"], EMPTY)
    if r["MHC"]:
        ax.plot(x, ypos["MHC"], "o", ms=7, color=INK2, mec="none")

for k, lab, col in rows:
    ax.text(-0.75, ypos[k], lab, ha="right", va="center", fontsize=FS_MID, color=col)
xl = -11.6
for keys, lab, col in [(("F_tier", "F_meth"), "Women", FEM), (("M_tier", "M_meth"), "Men", MAL), (("eMR", "MHC"), "Causal\nlayer", INK)]:
    yc = (ypos[keys[0]] + ypos[keys[1]]) / 2
    ax.text(xl, yc, lab, ha="center", va="center", fontsize=FS_BIG, fontweight="bold", color=col)
    ax.plot([xl + 1.7, xl + 1.7], [ypos[keys[0]] + 0.45, ypos[keys[1]] - 0.45], color=col, lw=3)

for g, lab in [("both", "Found in both sexes (21)"), ("female", "Women only (12)"), ("male", "Men only (6)")]:
    idx = df.index[df["found_in"] == g]
    x0, x1 = xs[idx.min()] - 0.45, xs[idx.max()] + 0.45
    ax.plot([x0, x1], [4.2, 4.2], color=INK2, lw=2)
    ax.text((x0 + x1) / 2, 4.33, lab, ha="center", va="bottom", fontsize=FS_MID, color=INK2)

ax.set_xlim(-13.0, xs[-1] + 0.6)
ax.set_ylim(ypos["MHC"] - 0.6, 5.1)
ax.axis("off")

handles = [
    Patch(fc=UP, label="higher in RA (expression up; hypermethylated; MR OR > 1)"),
    Patch(fc=DOWN, label="lower in RA (expression down; hypomethylated; MR OR < 1)"),
    Patch(fc=SURF, ec=DOWN, lw=1.6, label="MR estimate not significant"),
    Patch(fc=MIXED, label="mixed-direction DMRs"),
    Patch(fc=EMPTY, label="not significant or not tested"),
    Patch(fc=T1C, label="tier 1: causal in both layers + DEG + DMR"),
    Patch(fc=T2C, label="tier 2: supported cross-omics gene"),
    Line2D([], [], marker="o", ls="none", color=INK2, ms=7, label="gene in the extended MHC"),
]
fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.02, 0.005), ncol=3, fontsize=FS,
           frameon=False, handlelength=1.5, handleheight=1.2, columnspacing=1.4)
fig.text(0.02, 0.165, "colocalisation:  " + CO_SUPP + " supportive    " + CO_INC + " inconclusive    "
         + CO_DIST + " distinct variants    " + CO_MHC + " unreliable within the MHC",
         fontsize=FS, color=INK2, ha="left", va="bottom")
fig.savefig(OUT1, dpi=300, facecolor="white")
print("wrote", OUT1)

# =====================================================================
# Slide 2: scatter + counts
# =====================================================================
fig = plt.figure(figsize=(13.333, 7.5), facecolor="white")
gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.0], left=0.065, right=0.985, top=0.97, bottom=0.11, wspace=0.62)
axB = fig.add_subplot(gs[0, 0]); axC = fig.add_subplot(gs[0, 1])

pts = []
for _, r in df.iterrows():
    for sex, sfx in [("Women", "F"), ("Men", "M")]:
        if pd.notna(r[f"DMR_meandiff_{sfx}"]) and pd.notna(r[f"logFC_{sfx}"]):
            pts.append(dict(gene=r["gene"], sex=sex, x=100 * r[f"DMR_meandiff_{sfx}"], y=r[f"logFC_{sfx}"],
                            mixed=(r[f"DMR_dir_{sfx}"] == "mixed")))
pts = pd.DataFrame(pts)

axB.set_facecolor(SURF)
xmin, xmax, ymax = -3.4, 7.0, 0.80
axB.add_patch(Rectangle((0, -ymax), xmax, ymax, fc="#f1f1ee", ec="none", zorder=0))
axB.add_patch(Rectangle((xmin, 0), -xmin, ymax, fc="#f1f1ee", ec="none", zorder=0))
axB.axhline(0, color=MUTED, lw=1); axB.axvline(0, color=MUTED, lw=1)
axB.text(xmax - 0.1, -ymax + 0.03, "hyper · down\n(inverse)", ha="right", va="bottom", fontsize=FS, color=INK2, fontweight="bold")
axB.text(xmax - 0.1, ymax - 0.03, "hyper · up\n(same direction)", ha="right", va="top", fontsize=FS, color=INK2, fontweight="bold")
axB.text(xmin + 0.1, ymax - 0.03, "hypo · up\n(inverse)", ha="left", va="top", fontsize=FS, color=INK2, fontweight="bold")
axB.text(xmin + 0.1, -ymax + 0.03, "hypo · down\n(same direction)", ha="left", va="bottom", fontsize=FS, color=INK2, fontweight="bold")

for sex, col, mk in [("Women", FEM, "o"), ("Men", MAL, "s")]:
    d = pts[(pts.sex == sex) & (~pts.mixed)]
    axB.scatter(d.x, d.y, s=90, c=col, marker=mk, edgecolors="white", linewidths=1.2, zorder=3, label=sex)
    d = pts[(pts.sex == sex) & (pts.mixed)]
    if len(d):
        axB.scatter(d.x, d.y, s=90, facecolors="none", edgecolors=col, marker=mk, linewidths=1.8, zorder=3)

def place_labels(ax, d):
    dense = (d.x > -1.6) & (d.x < 2.0) & (d.y < 0.0)
    for k in d.index[~dense]:
        side = -1 if (d.x[k] > 4.5 or d.gene[k] == "PUS10") else 1
        ax.annotate(d.gene[k], xy=(d.x[k], d.y[k]), xytext=(side * 9, 0), textcoords="offset points",
                    ha="left" if side > 0 else "right", va="center", fontsize=FS, color=INK, zorder=4)
    dd = d[dense].sort_values("y", ascending=False)
    right = dd.iloc[::2]; left = dd.iloc[1::2]
    for sub, xcol, ha in [(right, 2.5, "left"), (left, -1.75, "right")]:
        sub = sub.sort_values("y", ascending=False)
        m = len(sub); ytop, ybot = -0.03, -0.66
        step = (ytop - ybot) / max(m - 1, 1)
        for j, k in enumerate(sub.index):
            ax.annotate(sub.gene[k] + (" (mixed)" if sub.mixed[k] else ""), xy=(sub.x[k], sub.y[k]), xytext=(xcol, ytop - j * step),
                        ha=ha, va="center", fontsize=FS, color=INK,
                        arrowprops=dict(arrowstyle="-", color="#b5b4ad", lw=0.7, shrinkA=0, shrinkB=4), zorder=4)

axB.set_xlim(xmin, xmax); axB.set_ylim(-ymax, ymax)
place_labels(axB, pts)
axB.set_xlabel("DMR methylation difference, RA − control (percentage points β)", fontsize=FS_MID, color=INK2)
axB.set_ylabel("expression log$_2$ fold change, RA vs control", fontsize=FS_MID, color=INK2)
for s in ["top", "right"]: axB.spines[s].set_visible(False)
for s in ["left", "bottom"]: axB.spines[s].set_color("#c3c2b7")
axB.tick_params(colors=INK2, labelsize=FS)
axB.legend(loc="upper left", bbox_to_anchor=(0.0, 0.86), fontsize=FS, frameon=False, handletextpad=0.3)

def pattern(r, sfx):
    e, m = r[f"DEG_dir_{sfx}"], r[f"DMR_dir_{sfx}"]
    if pd.isna(e): return None
    if pd.isna(m): return "DEG without DMR\n(network or causal evidence)"
    if m == "mixed": return "mixed-direction DMRs"
    e = "up" if e.startswith("Up") else "down"
    return {("down", "hyper"): "hyper · down (inverse)", ("up", "hypo"): "hypo · up (inverse)",
            ("down", "hypo"): "hypo · down (same)", ("up", "hyper"): "hyper · up (same)"}[(e, m)]

cats = ["hyper · down (inverse)", "hypo · up (inverse)", "hyper · up (same)", "hypo · down (same)",
        "mixed-direction DMRs", "DEG without DMR\n(network or causal evidence)"]
counts = {s: {c: 0 for c in cats} for s in ["Women", "Men"]}
for _, r in df.iterrows():
    for sex, sfx in [("Women", "F"), ("Men", "M")]:
        p = pattern(r, sfx)
        if p: counts[sex][p] += 1
assert sum(counts["Women"].values()) == 33 and sum(counts["Men"].values()) == 27

axC.set_facecolor(SURF)
yc = np.arange(len(cats))[::-1].astype(float); bh = 0.38
for j, (sex, col) in enumerate([("Women", FEM), ("Men", MAL)]):
    vals = [counts[sex][c] for c in cats]
    bars = axC.barh(yc + (0.5 - j) * (bh + 0.05), vals, height=bh, color=col, edgecolor="none", zorder=3)
    for b, v in zip(bars, vals):
        if v > 0:
            axC.text(b.get_width() + 0.3, b.get_y() + b.get_height() / 2, str(v), va="center", ha="left", fontsize=FS, color=INK)
axC.set_yticks(yc); axC.set_yticklabels(cats, fontsize=FS, color=INK)
axC.set_xlabel("number of cross-omics genes", fontsize=FS_MID, color=INK2)
axC.set_xlim(0, 22)
axC.xaxis.grid(True, color=GRID, lw=0.8, zorder=0); axC.set_axisbelow(True)
for s in ["top", "right", "left"]: axC.spines[s].set_visible(False)
axC.spines["bottom"].set_color("#c3c2b7")
axC.tick_params(axis="x", colors=INK2, labelsize=FS); axC.tick_params(axis="y", length=0)
axC.legend(handles=[Patch(fc=FEM, label="Women (33 genes)"), Patch(fc=MAL, label="Men (27 genes)")],
           loc="upper right", fontsize=FS, frameon=False)
fig.savefig(OUT2, dpi=300, facecolor="white")
print("wrote", OUT2)
