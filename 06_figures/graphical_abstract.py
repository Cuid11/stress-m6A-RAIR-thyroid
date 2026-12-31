# -*- coding: utf-8 -*-
"""Graphical abstract: m6A machinery -> reader sites on differentiation
transcripts -> TDS decline / dedifferentiation -> RAIR; drug reversal axis."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Ellipse
import numpy as np

fig, ax = plt.subplots(figsize=(13.4, 7.2))
ax.set_xlim(0, 134); ax.set_ylim(0, 72); ax.axis("off")

def box(x, y, w, h, text, fc, ec="none", fs=10, tc="white", bold=True, r=1.2):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0.4,rounding_size={r}",
                                fc=fc, ec=ec, lw=1.2, zorder=2))
    ax.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=fs,
            color=tc, fontweight="bold" if bold else "normal", zorder=3,
            linespacing=1.35)

def arrow(x1, y1, x2, y2, color="#555", lw=2.2, style="-|>", ls="-"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle=style,
                                 mutation_scale=16, color=color, lw=lw,
                                 linestyle=ls, zorder=1))

# ---- left: differentiated thyrocyte ----
ax.add_patch(Ellipse((14, 42), 17, 22, fc="#dceef7", ec="#3a7ca5", lw=1.5, zorder=2))
ax.add_patch(Circle((14, 42), 4.2, fc="#3a7ca5", ec="none", zorder=3))
ax.text(14, 57.5, "Differentiated thyrocyte", ha="center", fontsize=10.5,
        fontweight="bold", color="#1d4e6b")
ax.text(14, 29.5, "TDS high\nSLC5A5/NIS high\niodine uptake +", ha="center",
        va="top", fontsize=8.5, color="#1d4e6b", linespacing=1.4)

# ---- right: dedifferentiated cell ----
ax.add_patch(Ellipse((120, 42), 17, 22, fc="#f7dcdc", ec="#b0413e", lw=1.5, zorder=2))
ax.add_patch(Circle((120, 42), 4.2, fc="#b0413e", ec="none", zorder=3))
ax.text(120, 57.5, "Dedifferentiated / RAIR", ha="center", fontsize=10.5,
        fontweight="bold", color="#7d2a28")
ax.text(120, 29.5, "TDS low\nSLC5A5/NIS low\niodine uptake -", ha="center",
        va="top", fontsize=8.5, color="#7d2a28", linespacing=1.4)

arrow(23.5, 42, 110.5, 42, color="#888", lw=3)
ax.text(36.5, 44.3, "dedifferentiation", ha="center", fontsize=9.5, color="#555",
        style="italic")

# ---- top: seed pool (honest framing) ----
box(8, 63, 44, 7.5, "Stress-response gene pool (145 genes)\nseed only — not stress-specific (permutation P=0.43 / 0.78)",
    "#8a8f98", fs=8.5)
arrow(40, 63, 60, 45.5, color="#8a8f98", lw=1.6, ls="--")

# ---- middle: m6A machinery hub ----
box(58, 52, 34, 16, "", "#eef3f8", ec="#2e5f8a", fs=9)
ax.text(75, 66.4, "m6A machinery (coupled to TDS)", ha="center", fontsize=10,
        fontweight="bold", color="#1d4e6b")
ax.text(75, 61.5, "Erasers  FTO / ALKBH5  ↓", ha="center", fontsize=9.5,
        color="#7d2a28", fontweight="bold")
ax.text(75, 57.5, "Readers  IGF2BP2 / IGF2BP3", ha="center", fontsize=9.5,
        color="#1d4e6b", fontweight="bold")
ax.text(75, 54.2, "CLIP sites on SLC5A5 · PAX8 · TG · TSHR · TPO · NKX2-1",
        ha="center", fontsize=7.8, color="#444")

# ---- center: signature ----
box(52, 34, 46, 10.5, "47-gene m6A-coupled signature (18-gene primary)\n"
    "tracks TDS:  TCGA 0.90 · GSE151179 0.63 · GSE33630 0.89\nGSE126698 0.81 · single-cell pseudobulk 0.89",
    "#2e5f8a", fs=8.6)
arrow(75, 52, 75, 45.3)

# ---- bottom: drug reversal ----
box(42, 12, 50, 12, "LINCS L1000 reversal fingerprint\n"
    "dabrafenib · trametinib · selumetinib  (redifferentiation drugs)\n"
    "+ PI3K/mTOR inhibitors (torin-1 · NVP-BEZ235 · AZD-8055)",
    "#3a7d5d", fs=8.8)
arrow(67, 24.5, 67, 33.2, color="#3a7d5d", lw=2.2)
ax.text(69, 29, "reverse", fontsize=8.5, color="#3a7d5d", style="italic")

# ---- right-side evidence stack ----
box(98, 63, 33, 7.5, "Site-level CLIP evidence: 3,680 sites / 47 genes\n63 sites on 6/6 core differentiation transcripts",
    "#b0762a", fs=8.3)
arrow(100, 63, 88, 60.5, color="#b0762a", lw=1.6, ls="--")

ax.text(67, 4.5, "Convergent public-data evidence: bulk TCGA + 3 independent GEO cohorts · single-cell atlas · population survey · "
        "m6A perturbation databases · drug perturbation library",
        ha="center", fontsize=8.2, color="#666")

plt.tight_layout()
plt.savefig("pilot分析/figures/graphical_abstract.png", dpi=300,
            bbox_inches="tight", facecolor="white")
print("saved graphical_abstract.png")
