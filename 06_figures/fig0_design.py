# -*- coding: utf-8 -*-
"""Figure 1A — study design schematic (four-layer evidence framework)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

DARK, PRIMARY, LIGHT, FILL = "#263238", "#37474F", "#78909C", "#EEF3F6"
ACCENT = "#B3543F"
GREEN = "#3E6B5A"

fig, ax = plt.subplots(figsize=(10.5, 6.0), dpi=200)
ax.set_xlim(0, 100); ax.set_ylim(0, 60); ax.axis("off")

def box(x, y, w, h, title, lines, fc=FILL, ec=PRIMARY, title_color=DARK, fontsize=7.6):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.6,rounding_size=1.2",
                                fc=fc, ec=ec, lw=1.2))
    ax.text(x + w/2, y + h - 2.6, title, ha="center", va="center",
            fontsize=8.6, fontweight="bold", color=title_color)
    ax.text(x + w/2, y + (h - 4.4)/2, "\n".join(lines), ha="center", va="center",
            fontsize=fontsize, color=DARK, linespacing=1.45)

def arrow(x1, y1, x2, y2, color=PRIMARY, lw=1.6):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                 mutation_scale=13, color=color, lw=lw, shrinkA=0, shrinkB=0))

ax.text(50, 57.5, "Stress x m6A dual-hotspot design: four-layer convergent evidence",
        ha="center", fontsize=11, fontweight="bold", color=DARK)

box(6, 44, 26, 9, "Hotspot 1 - Chronic stress",
    ["GO:BP glucocorticoid /", "catecholamine / adrenergic", "gene sets  (n = 145)"],
    fc="#F7ECE9", ec=ACCENT)
box(38, 44, 24, 9, "Hotspot 2 - m6A machinery",
    ["25 regulators:", "10 writers / 2 erasers", "13 readers"],
    fc="#F7ECE9", ec=ACCENT)

box(70, 44, 26, 9, "Coupling & selection",
    ["|Spearman rho| >= 0.4  ->  55 candidates", "LASSO vs TDS (10-fold CV)",
     "47-gene / 18-gene signature"], fc="#FFFFFF", ec=PRIMARY)
arrow(32, 48.5, 70, 48.5, color=ACCENT)
arrow(62, 48.5, 70, 48.5, color=ACCENT)

layers = [
    ("Layer 1 - Discovery", ["TCGA-THCA", "505 tumors / 59 normals",
     "ALKBH5 rho=+0.54, IGF2BP2 rho=-0.52", "BRAF-adjusted; training rho=0.93"]),
    ("Layer 2 - External valid.", ["GSE151179 (metastatic PTC)", "39 tumors / 13 normals",
     "35 RAIR vs 4 RAI-avid", "signature vs TDS rho=0.63, P=1.8e-05"]),
    ("Layer 3 - Single-cell", ["GSE184362", "177,490 cells, 21 samples",
     "follicular > p-EMT > dediff", "RAIR mets: both scores lowest"]),
    ("Layer 4 - Population", ["NHANES 2005-2018", "n = 70,190 (83 cases)",
     "survey-weighted logistic regr.", "sleep disturb. OR=1.66, P=0.015"]),
]
xs = [2.5, 27.5, 52.5, 77.5]
ax.plot([12.75, 87.25], [41.2, 41.2], color=PRIMARY, lw=1.2)
arrow(83, 44, 83, 41.2, lw=1.2)
for (title, lines), x in zip(layers, xs):
    box(x, 20, 20.5, 15, title, lines, fontsize=7.0)
    arrow(x + 10.25, 41.2, x + 10.25, 35.8, lw=1.2)

box(20, 4, 60, 10, "Convergent conclusion",
    ["A stress x m6A coupled transcriptional program tracks thyrocyte dedifferentiation",
     "and the radioiodine-refractory state; FTO/ALKBH5 axis + IGF2BP-NIS link nominated"],
    fc="#EAF1EE", ec=GREEN, fontsize=7.8)
arrow(12.75, 20, 35, 14.6, lw=1.1, color=LIGHT)
arrow(37.75, 20, 45, 14.6, lw=1.1, color=LIGHT)
arrow(62.75, 20, 55, 14.6, lw=1.1, color=LIGHT)
arrow(87.25, 20, 65, 14.6, lw=1.1, color=LIGHT)

plt.tight_layout(pad=0.4)
out = r"D:\投稿\双热点基因\双热点基因\pilot分析\figures\fig0_design.png"
plt.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
print("saved", out)