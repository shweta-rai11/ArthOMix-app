import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Polygon
from matplotlib import font_manager
from PIL import Image
import os

OUT = "/Users/swetarai/ArthOMix/figures/slides"
os.makedirs(OUT, exist_ok=True)

# Font: prefer Arial/Helvetica to match existing figures
for f in ["Arial", "Helvetica", "Helvetica Neue"]:
    if any(f == x.name for x in font_manager.fontManager.ttflist):
        plt.rcParams["font.family"] = f
        break

BLUE, ORANGE, TEAL, PURPLE = "#0072B2", "#D55E00", "#009E73", "#7B4EA3"
INK, MUTED, LINE, PANEL = "#1F2933", "#5B6770", "#C9D1D9", "#F3F6F9"
FEM, MAL = "#D55E00", "#0072B2"

def box(ax, x, y, w, h, text, fc="white", ec=LINE, fs=13, bold=False, tc=INK, lw=1.4, sub=None, subfs=10.5, r=0.06):
    p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                       fc=fc, ec=ec, lw=lw, zorder=2)
    ax.add_patch(p)
    if sub:
        ax.text(x+w/2, y+h/2+0.09, text, ha="center", va="center", fontsize=fs,
                fontweight="bold" if bold else "normal", color=tc, zorder=3)
        ax.text(x+w/2, y+h/2-0.12, sub, ha="center", va="center", fontsize=subfs, color=MUTED, zorder=3)
    else:
        ax.text(x+w/2, y+h/2, text, ha="center", va="center", fontsize=fs,
                fontweight="bold" if bold else "normal", color=tc, zorder=3)

def arrow(ax, x0, y0, x1, y1, color=MUTED, lw=1.8, style="-|>", ms=14, rad=0.0):
    a = FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style, mutation_scale=ms,
                        color=color, lw=lw, zorder=1, connectionstyle=f"arc3,rad={rad}")
    ax.add_patch(a)

def dots(ax, cx, cy, pattern, r=0.045, gap=0.11):
    """pattern: list of 'F'/'M'/'.' (dim) drawn in a row centred at cx."""
    n = len(pattern); x0 = cx - gap*(n-1)/2
    for i, p in enumerate(pattern):
        col = {"F": FEM, "M": MAL, ".": "#DDE3E9"}[p]
        ax.add_patch(Circle((x0+i*gap, cy), r, fc=col, ec="none", zorder=3))

# ---------------------------------------------------------------- Figure 1: concept
fig, ax = plt.subplots(figsize=(13.33, 6.2), dpi=200)
ax.set_xlim(0, 13.33); ax.set_ylim(0, 6.2); ax.axis("off")
fig.patch.set_facecolor("white")

ax.text(0.45, 5.75, "Two ideas behind ArthOMix", fontsize=20, fontweight="bold", color=INK, va="center")

# ---- Left panel
ax.add_patch(FancyBboxPatch((0.45, 0.55), 6.0, 4.75, boxstyle="round,pad=0,rounding_size=0.12",
                            fc=PANEL, ec="none", zorder=0))
ax.text(0.75, 4.95, "1", fontsize=26, fontweight="bold", color=BLUE, va="center")
ax.text(1.25, 5.02, "Sex is a design choice", fontsize=16, fontweight="bold", color=INK, va="center")
ax.text(1.25, 4.68, "not a covariate adjusted away", fontsize=12, color=MUTED, va="center")

designs = [
    ("Pooled",       "one model, all samples",        ["F","M","F","M","F","M"], 3.85),
    ("Stratified",   "female and male analysed apart", ["F","F","F",".","M","M","M"], 2.85),
    ("Sex-specific", "interaction: sex × disease", ["F","M","F","M","F","M"], 1.85),
]
for name, sub, pat, y in designs:
    box(ax, 0.8, y-0.36, 2.55, 0.72, name, sub=sub, fs=13, bold=True, fc="white")
    dots(ax, 4.0, y, pat)
    arrow(ax, 4.55, y, 5.05, 3.0 if True else y, color=MUTED, rad=0.0)
# stratified dots: draw a divider
ax.plot([4.0, 4.0], [2.72, 2.98], color=MUTED, lw=1.2, zorder=4)
# sex-specific: draw a small "x" interaction mark by shading pairs
box(ax, 5.1, 2.45, 1.15, 1.1, "One\nanalysis", fs=12.5, bold=True, fc=BLUE, ec=BLUE, tc="white", r=0.1)
ax.text(3.45, 0.95, "Every comparison, in every module, can run all three ways.",
        fontsize=11, color=MUTED, ha="center", va="center", style="italic")

# ---- Right panel
ax.add_patch(FancyBboxPatch((6.85, 0.55), 6.0, 4.75, boxstyle="round,pad=0,rounding_size=0.12",
                            fc=PANEL, ec="none", zorder=0))
ax.text(7.15, 4.95, "2", fontsize=26, fontweight="bold", color=ORANGE, va="center")
ax.text(7.65, 5.02, "Evidence has to converge", fontsize=16, fontweight="bold", color=INK, va="center")
ax.text(7.65, 4.68, "a biomarker earns credibility across omics layers", fontsize=12, color=MUTED, va="center")

layers = [
    ("Expression",  "DEG, WGCNA modules",       BLUE,   3.85),
    ("Methylation", "DMP / DMR, co-methylation", TEAL,   2.85),
    ("Genetics",    "eQTL / mQTL, MR", PURPLE, 1.85),
]
for name, sub, col, y in layers:
    box(ax, 7.2, y-0.36, 2.6, 0.72, name, sub=sub, fs=13, bold=True, fc="white", ec=col, lw=2.0)
    arrow(ax, 9.85, y, 10.75, 3.0, color=col, lw=2.0)

box(ax, 10.8, 2.15, 1.85, 1.7, "", fc="white", ec=ORANGE, lw=2.0, r=0.1)
ax.text(11.725, 3.58, "Biomarker card", fontsize=12.5, fontweight="bold", color=INK, ha="center", va="center")
rows = [("Expression", BLUE, "✔"), ("Methylation", TEAL, "✔"), ("Genetics", PURPLE, "✔")]
for i, (lab, col, mk) in enumerate(rows):
    yy = 3.22 - i*0.33
    ax.text(10.98, yy, lab, fontsize=10.5, color=MUTED, va="center")
    ax.plot([12.30, 12.40, 12.56], [yy-0.01, yy-0.10, yy+0.09], color=col, lw=2.6, solid_capstyle="round", zorder=4)
ax.text(11.725, 2.28, "converging", fontsize=10, color=ORANGE, ha="center", va="center", fontweight="bold")
ax.text(9.85, 0.95, "Cross-Omics turns separate results into one verdict per candidate.",
        fontsize=11, color=MUTED, ha="center", va="center", style="italic")

fig.savefig(f"{OUT}/Slide1_concept_two_ideas.png", bbox_inches="tight", facecolor="white")
plt.close(fig)

# ---------------------------------------------------------------- Figure 2: workflow strip
fig, ax = plt.subplots(figsize=(13.33, 5.6), dpi=200)
ax.set_xlim(0, 13.33); ax.set_ylim(0, 5.6); ax.axis("off")
fig.patch.set_facecolor("white")

ax.text(0.45, 5.15, "One environment, from raw data to an interpreted candidate", fontsize=19,
        fontweight="bold", color=INK, va="center")

# data entry pills
entries = [("Preloaded cohort", "curated RA datasets"), ("GEO accession", "fetched on demand"), ("Your upload", "CSV / RDS, as-is")]
ex0 = 0.7
for i, (t, s) in enumerate(entries):
    x = ex0 + i*2.35
    box(ax, x, 3.75, 2.15, 0.78, t, sub=s, fs=12, bold=True, fc="white", ec=BLUE, lw=1.8)
    ax.plot([x+1.075, x+1.075], [3.72, 3.45], color=BLUE, lw=1.6, zorder=1)
ax.plot([ex0+1.075, ex0+2*2.35+1.075], [3.45, 3.45], color=BLUE, lw=1.6, zorder=1)
arrow(ax, ex0+1.075, 3.45, ex0+1.075, 3.14, color=BLUE, lw=1.6)
ax.text(7.95, 4.14, "three entry points, each pipeline kept separate", fontsize=11, color=MUTED, va="center", style="italic")

# chevron strip
steps = ["Choose\ndata", "Choose\nanalysis", "Check\nsamples", "Run\nanalysis",
         "Explore\nbiomarkers", "Biomarker\nmodelling", "Validate", "Interpret"]
cols = [BLUE, BLUE, BLUE, TEAL, TEAL, ORANGE, ORANGE, PURPLE]
x0, y0, w, h, notch = 0.55, 2.15, 1.58, 0.95, 0.22
for i, (s, c) in enumerate(zip(steps, cols)):
    x = x0 + i*(w - 0.02)
    pts = [(x, y0), (x+w-notch, y0), (x+w, y0+h/2), (x+w-notch, y0+h), (x, y0+h)]
    if i > 0: pts.append((x+notch, y0+h/2))
    ax.add_patch(Polygon(pts, closed=True, fc=c, ec="white", lw=2, zorder=2))
    ax.text(x + w/2 + (0.08 if i>0 else 0), y0+h/2, s, ha="center", va="center", fontsize=11.5,
            color="white", fontweight="bold", zorder=3)
    ax.text(x + w/2 + (0.08 if i>0 else 0), y0+h+0.16, str(i+1), ha="center", va="center", fontsize=10, color=MUTED)

# module brackets
mods = [("Transcriptomics", BLUE, 0.55, 3.8), ("Methylomics", TEAL, 3.9, 7.15), ("Cross-Omics", ORANGE, 7.25, 10.5), ("Multi-Omics", PURPLE, 10.6, 13.0)]
ax.text(0.55, 1.62, "Four modules share the same guided steps", fontsize=11, color=MUTED, va="center")
for i, (m, c, xa, xb) in enumerate(mods):
    xx = 0.55 + i*3.15
    box(ax, xx, 0.85, 2.95, 0.55, m, fs=12.5, bold=True, fc="white", ec=c, lw=2.0, tc=c, r=0.28)
ax.text(6.66, 0.35, "No code required  ·  every run writes a provenance manifest  ·  results flow between modules",
        fontsize=11, color=MUTED, ha="center", va="center")

fig.savefig(f"{OUT}/Slide2_workflow_strip.png", bbox_inches="tight", facecolor="white")
plt.close(fig)

# ---------------------------------------------------------------- Figure 3: composed evidence panel
A = Image.open("/Users/swetarai/ArthOMix/figures/Fig3_case_study3_quadrant.png").convert("RGB")
B = Image.open("/Users/swetarai/ArthOMix/figures/FigS4b_case_study4_auroc_comparison.png").convert("RGB")
H = 1500
A = A.resize((int(A.width*H/A.height), H), Image.LANCZOS)
B = B.resize((int(B.width*H/B.height), H), Image.LANCZOS)
pad, top = 60, 140
W = A.width + B.width + pad*3
foot = 130
canvas = Image.new("RGB", (W, H + top + pad + foot), "white")
canvas.paste(A, (pad, top)); canvas.paste(B, (A.width + pad*2, top))
from PIL import ImageDraw, ImageFont
d = ImageDraw.Draw(canvas)
try:
    fnt = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial Bold.ttf", 64)
    fnt2 = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial.ttf", 44)
except Exception:
    fnt = fnt2 = ImageFont.load_default()
d.text((pad, 30), "A", font=fnt, fill=INK)
d.text((A.width + pad*2, 30), "B", font=fnt, fill=INK)
d.text((pad+90, 42), "Cross-omics convergence on independent cohorts", font=fnt2, fill=MUTED)
d.text((A.width + pad*2 + 90, 42), "Held-out validation, reported honestly", font=fnt2, fill=MUTED)
try:
    fnt3 = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial.ttf", 46)
    fnt3b = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial Bold.ttf", 46)
except Exception:
    fnt3 = fnt3b = ImageFont.load_default()
fy = H + top + pad + 20
d.line([(pad, fy - 30), (W - pad, fy - 30)], fill=LINE, width=3)
lead = "Backed by 1,151 automated tests in 114 files, "
rest = "run on every commit: anti-leakage controls, planted-signal fixtures, same-patient gate."
d.text((pad, fy), lead, font=fnt3b, fill=INK)
lw_ = d.textlength(lead, font=fnt3b)
d.text((pad + lw_, fy), rest, font=fnt3, fill=MUTED)
canvas.save(f"{OUT}/Slide3_evidence_panel.png", dpi=(200, 200))
print("done")
