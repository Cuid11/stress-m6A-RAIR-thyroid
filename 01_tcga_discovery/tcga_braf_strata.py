# -*- coding: utf-8 -*-
"""BRAF-stratified check: does m6A-TDS correlation survive within BRAF-V600E and non-BRAF strata?"""
import gzip, json, os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = r"D:\投稿\双热点基因\双热点基因\pilot分析\data"
FIG = r"D:\投稿\双热点基因\双热点基因\pilot分析\figures"
os.makedirs(FIG, exist_ok=True)

TDS16 = ["DIO1","DIO2","DUOX1","DUOX2","FOXE1","GLIS3","NKX2-1","PAX8",
         "SLC26A4","SLC5A5","SLC5A8","TG","THRB","TPO","TSHR","TFF3"]

with gzip.open(f"{DATA}/THCA_HiSeqV2.gz", "rt") as f:
    expr = pd.read_csv(f, sep="\t", index_col=0)
expr.index = expr.index.astype(str).str.split("|").str[0]
expr = expr[~expr.index.duplicated(keep="first")]
tumor = [c for c in expr.columns if len(c) >= 15 and c[13:15] == "01"]
X = expr[tumor].copy()

mut = json.load(open(f"{DATA}/tcga_thca_braf_ras.json"))
braf_cases = {s[:12] for s, v in mut.items() if any(a.startswith("BRAF") for a in v)}
ras_cases = {s[:12] for s, v in mut.items() if any(a.startswith(("NRAS","HRAS","KRAS")) for a in v)}
case = pd.Series({c: c[:12] for c in tumor})
is_braf = case.isin(braf_cases)
is_ras = case.isin(ras_cases)
group = pd.Series("WT/other", index=tumor)
group[is_braf.values] = "BRAF_V600E"
group[is_ras.values] = "RAS"
print(group.value_counts().to_string())

zX = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1), axis=0)
TDS = zX.loc[[g for g in TDS16 if g in zX.index]].mean(axis=0)

print("\nTDS by group:")
for g in ["BRAF_V600E","RAS","WT/other"]:
    v = TDS[group == g]
    print(f"  {g}: n={len(v)}, median={v.median():.2f}")

genes = ["METTL3","FTO","ALKBH5","IGF2BP2","IGF2BP3","NR3C1","ADRB2"]
print("\nstratified Spearman (gene vs TDS):")
res = {}
for g in genes:
    res[g] = {}
    for grp in ["BRAF_V600E","RAS","WT/other"]:
        m = group == grp
        if m.sum() < 30: res[g][grp] = (np.nan, np.nan); continue
        r, p = stats.spearmanr(X.loc[g][m], TDS[m])
        res[g][grp] = (r, p)
        print(f"  {g:9s} {grp:10s} n={m.sum():4d} rho={r:+.3f} P={p:.1e}")

# partial correlation: ALKBH5 ~ TDS controlling for BRAF (rank-based)
def partial_spearman(x, y, z):
    rx, ry, rz = stats.rankdata(x), stats.rankdata(y), stats.rankdata(z)
    mx = np.polyfit(rz, rx, 1); my = np.polyfit(rz, ry, 1)
    ex = rx - np.polyval(mx, rz); ey = ry - np.polyval(my, rz)
    return stats.pearsonr(ex, ey)

print("\npartial correlation controlling for BRAF status:")
z = is_braf.astype(float).values
for g in genes:
    r, p = partial_spearman(X.loc[g].values, TDS.values, z)
    print(f"  {g:9s} partial r={r:+.3f} P={p:.1e}")

# figure: TDS by group + ALKBH5 within strata
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
order = ["BRAF_V600E","RAS","WT/other"]
data = [TDS[group == g].values for g in order]
bp = axes[0].boxplot(data, labels=["BRAF-mutant","RAS","WT/other"], patch_artist=True)
for patch, c in zip(bp["boxes"], ["#d1495b","#2e86ab","#999999"]):
    patch.set_facecolor(c); patch.set_alpha(0.6)
axes[0].set_ylabel("TDS"); axes[0].set_title("TDS by driver group")
for g, c in [("ALKBH5","#2e86ab"), ("METTL3","#d1495b")]:
    pass
g = "ALKBH5"
disp = {"BRAF_V600E": "BRAF-mutant", "RAS": "RAS", "WT/other": "WT/other"}
for grp, c in [("BRAF_V600E","#d1495b"), ("RAS","#2e86ab"), ("WT/other","#999999")]:
    m = group == grp
    axes[1].scatter(X.loc[g][m], TDS[m], s=6, alpha=0.5, label=f"{disp[grp]} (n={m.sum()})", color=c, edgecolor="none")
    mm, bb = np.polyfit(X.loc[g][m], TDS[m], 1)
    xs = np.linspace(X.loc[g][m].min(), X.loc[g][m].max(), 20)
    axes[1].plot(xs, mm*xs+bb, color=c, lw=1.5)
axes[1].set_xlabel("ALKBH5 (log2 norm)"); axes[1].set_ylabel("TDS")
axes[1].set_title("ALKBH5 vs TDS within strata"); axes[1].legend(fontsize=8)
plt.tight_layout(); plt.savefig(f"{FIG}/fig4_BRAF_strata.png", dpi=160); plt.close()
print("\nDONE")

# --- signature-level stability within BRAF strata (added 2026-12-02; reports rho=0.82/0.94) ---
# stratification uses the same `group` definition as Methods 4.1 (BRAF assigned first,
# RAS overwrites: the single BRAF/KRAS double-mutant patient falls in the RAS stratum),
# giving BRAF-mutant n=240 / BRAF-negative n=265.
coef = pd.read_csv(f"{FIG}/signature_lasso_TDS.csv", index_col=0).iloc[:, 0]
sig_genes = [g for g in coef.index if g in zX.index]
sig = zX.loc[sig_genes].mul(coef[sig_genes], axis=0).sum(axis=0)
r_all, p_all = stats.spearmanr(sig, TDS)
mb = (group == "BRAF_V600E").values
r_b, p_b = stats.spearmanr(sig[mb], TDS[mb])
r_n, p_n = stats.spearmanr(sig[~mb], TDS[~mb])
print(f"\nsignature vs TDS: all n={len(sig)} rho={r_all:.3f}")
print(f"  BRAF-mutant  n={mb.sum()} rho={r_b:.3f} P={p_b:.1e}")
print(f"  BRAF-negative n={(~mb).sum()} rho={r_n:.3f} P={p_n:.1e}")
