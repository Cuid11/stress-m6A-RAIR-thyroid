# -*- coding: utf-8 -*-
"""Pilot: m6A machinery vs thyroid differentiation (TDS) in TCGA-THCA."""
import gzip
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = r"D:\投稿\双热点基因\双热点基因\pilot分析\data"
FIG = r"D:\投稿\双热点基因\双热点基因\pilot分析\figures"
import os
os.makedirs(FIG, exist_ok=True)

TDS16 = ["DIO1","DIO2","DUOX1","DUOX2","FOXE1","GLIS3","NKX2-1","PAX8",
         "SLC26A4","SLC5A5","SLC5A8","TG","THRB","TPO","TSHR","TFF3"]
M6A = {"writers": ["METTL3","METTL14","METTL16","WTAP","VIRMA","RBM15","RBM15B","ZC3H13","CBLL1","PCIF1"],
       "erasers": ["FTO","ALKBH5"],
       "readers": ["YTHDF1","YTHDF2","YTHDF3","YTHDC1","YTHDC2","IGF2BP1","IGF2BP2","IGF2BP3",
                   "HNRNPA2B1","HNRNPC","HNRNPG","RBMX","LRPPRC","FMR1","ELAVL1"]}
ALL_M6A = sum(M6A.values(), [])
STRESS_PROXY = ["NR3C1","ADRB2","ADRB1","CREB1"]

# ---- load expression (genes x samples, log2(norm+1)) ----
print("loading expression...")
with gzip.open(f"{DATA}/THCA_HiSeqV2.gz", "rt") as f:
    expr = pd.read_csv(f, sep="\t", index_col=0)
expr.index = expr.index.astype(str).str.split("|").str[0]
expr = expr[~expr.index.duplicated(keep="first")]
print("expr:", expr.shape)

# tumor samples only (barcode position 14-15 == '01')
tumor = [c for c in expr.columns if len(c) >= 15 and c[13:15] == "01"]
normal = [c for c in expr.columns if len(c) >= 15 and c[13:15] == "11"]
print("tumor:", len(tumor), "normal:", len(normal))

X = expr[tumor]
Xn = expr[normal]

# resolve gene-symbol aliases BEFORE any correlation (fixes VIRMA NaN bug)
for a, b in {"VIRMA": "KIAA1429"}.items():
    if a not in X.index and b in X.index:
        X.loc[a] = X.loc[b]; Xn.loc[a] = Xn.loc[b]

def zrow(g):
    if g not in X.index:
        return None
    v = pd.concat([X.loc[g], Xn.loc[g]])  # z against tumor+normal reference
    return (v - v.mean()) / v.std()

zTDS = pd.DataFrame({g: zrow(g) for g in TDS16 if zrow(g) is not None})
tds_all = zTDS.mean(axis=1)
TDS = tds_all[tumor]; TDS_n = tds_all[normal]
print("TDS genes found:", list(zTDS.columns))

# ---- correlations: each m6A regulator vs TDS ----
rows = []
for g in ALL_M6A + STRESS_PROXY:
    if g not in X.index:
        rows.append((g, np.nan, np.nan)); continue
    v = X.loc[g]
    r, p = stats.spearmanr(v, TDS)
    rows.append((g, r, p))
cor = pd.DataFrame(rows, columns=["gene", "rho", "p"]).set_index("gene")
grp = {}
for k, v in M6A.items():
    for g in v: grp[g] = k
for g in STRESS_PROXY: grp[g] = "stress-proxy"
cor["group"] = [grp.get(g, "?") for g in cor.index]
cor = cor.sort_values("rho")
cor.to_csv(f"{FIG}/tcga_m6A_vs_TDS_correlations.csv")
dropped = cor.index[cor["rho"].isna()].tolist()
print("not assayed in HiSeqV2 (excluded from plot):", dropped)
cor_plot = cor.dropna(subset=["rho"])
print(cor.round(3).to_string())

# ---- figure 1: correlation barplot ----
colors = {"writers": "#d1495b", "erasers": "#2e86ab", "readers": "#8e7cc3", "stress-proxy": "#e8a33d"}
fig, ax = plt.subplots(figsize=(9, 7))
ax.barh(cor_plot.index, cor_plot["rho"], color=[colors[g] for g in cor_plot["group"]], edgecolor="white")
ax.axvline(0, color="grey", lw=0.8)
ax.set_xlabel("Spearman rho with Thyroid Differentiation Score (TDS)")
ax.set_title("TCGA-THCA (n=%d tumors): 25 detectable m6A regulators (of 27 candidates) vs TDS" % len(tumor))
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=c, label=lbl) for lbl, c in colors.items()], loc="lower right")
plt.tight_layout(); plt.savefig(f"{FIG}/fig1_m6A_vs_TDS_barplot.png", dpi=160); plt.close()

# ---- figure 2: key scatters ----
keys = [("METTL3", "#d1495b"), ("FTO", "#2e86ab"), ("ALKBH5", "#2e86ab"), ("IGF2BP2", "#8e7cc3")]
fig, axes = plt.subplots(1, 4, figsize=(16, 4))
for ax, (g, c) in zip(axes, keys):
    v = X.loc[g]
    r, p = stats.spearmanr(v, TDS)
    ax.scatter(v, TDS, s=6, alpha=0.45, color=c, edgecolor="none")
    m, b = np.polyfit(v, TDS, 1)
    xs = np.linspace(v.min(), v.max(), 50)
    ax.plot(xs, m * xs + b, color="black", lw=1)
    ax.set_xlabel(f"{g} (log2 norm)"); ax.set_ylabel("TDS")
    ax.set_title(f"{g} vs TDS\nrho={r:.2f}, P={p:.1e}")
plt.tight_layout(); plt.savefig(f"{FIG}/fig2_key_scatters.png", dpi=160); plt.close()

# ---- figure 3: heatmap of m6A regulators across TDS quartiles ----
q = pd.qcut(TDS, 4, labels=["Q1(low TDS)", "Q2", "Q3", "Q4(high TDS)"])
zreg = pd.DataFrame({g: zrow(g)[tumor] for g in ALL_M6A if zrow(g) is not None})
ztds_sub = zTDS.loc[tumor]
mat = pd.concat([zreg, ztds_sub], axis=1)
ord_idx = TDS.sort_values().index
fig, ax = plt.subplots(figsize=(12, 7))
im = ax.imshow(mat.loc[ord_idx].T, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
ax.set_yticks(range(mat.shape[1])); ax.set_yticklabels(mat.columns, fontsize=7)
qs = q.loc[ord_idx]
bounds = [0] + [int((qs == l).cumsum().max()) for l in qs.unique()]
for b in bounds[1:-1]:
    ax.axvline(b, color="black", lw=1)
ax.set_xticks([(bounds[i] + bounds[i + 1]) / 2 for i in range(4)])
ax.set_xticklabels(["Q1\n(dediff)", "Q2", "Q3", "Q4\n(diff)"])
ax.set_title("m6A regulators + TDS genes across TDS quartiles (z-score)")
fig.colorbar(im, ax=ax, shrink=0.6)
plt.tight_layout(); plt.savefig(f"{FIG}/fig3_heatmap_TDS_quartiles.png", dpi=160); plt.close()

# ---- tumor vs normal for key genes ----
print("\n--- tumor vs normal (Wilcoxon) ---")
for g in ["METTL3","FTO","ALKBH5","SLC5A5","PAX8"]:
    if g in X.index and g in Xn.index:
        s, p = stats.mannwhitneyu(X.loc[g], Xn.loc[g])
        print(f"{g}: tumor median={X.loc[g].median():.2f}, normal median={Xn.loc[g].median():.2f}, P={p:.1e}")
print("\nTDS: tumor median=%.2f, normal median=%.2f" % (TDS.median(), TDS_n.median()))
s, p = stats.mannwhitneyu(TDS, TDS_n)
print("TDS tumor vs normal P=%.1e" % p)

# ---- writer/eraser composite scores vs TDS ----
w = pd.DataFrame({g: zrow(g)[tumor] for g in M6A["writers"] if zrow(g) is not None}).mean(axis=1)
e = pd.DataFrame({g: zrow(g)[tumor] for g in M6A["erasers"] if zrow(g) is not None}).mean(axis=1)
for name, sc in [("writer_score", w), ("eraser_score", e), ("eraser-writer", e - w)]:
    r, p = stats.spearmanr(sc, TDS)
    print(f"{name} vs TDS: rho={r:.3f}, P={p:.1e}")

print("\nDONE")
