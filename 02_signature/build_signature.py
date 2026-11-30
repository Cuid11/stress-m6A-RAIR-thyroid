# -*- coding: utf-8 -*-
"""Signature building: SRG x m6A-coexpressed candidates -> LASSO on TDS (TCGA-THCA)."""
import gzip, os
import numpy as np
import pandas as pd
from scipy import stats

DATA = r"D:\投稿\双热点基因\双热点基因\pilot分析\data"
FIG = r"D:\投稿\双热点基因\双热点基因\pilot分析\figures"
os.makedirs(FIG, exist_ok=True)

TDS16 = ["DIO1","DIO2","DUOX1","DUOX2","FOXE1","GLIS3","NKX2-1","PAX8",
         "SLC26A4","SLC5A5","SLC5A8","TG","THRB","TPO","TSHR","TFF3"]
M6A_REG = ["METTL3","METTL14","METTL16","WTAP","KIAA1429","RBM15","RBM15B","ZC3H13","CBLL1","PCIF1",
           "FTO","ALKBH5","YTHDF1","YTHDF2","YTHDF3","YTHDC1","YTHDC2","IGF2BP1","IGF2BP2","IGF2BP3",
           "HNRNPA2B1","HNRNPC","RBMX","LRPPRC","FMR1","ELAVL1"]

with gzip.open(f"{DATA}/THCA_HiSeqV2.gz", "rt") as f:
    expr = pd.read_csv(f, sep="\t", index_col=0)
expr.index = expr.index.astype(str).str.split("|").str[0]
expr = expr[~expr.index.duplicated(keep="first")]
if "VIRMA" not in expr.index and "KIAA1429" in expr.index:
    pass
tumor = [c for c in expr.columns if len(c) >= 15 and c[13:15] == "01"]
X = expr[tumor]
zX = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1), axis=0)
TDS = zX.loc[[g for g in TDS16 if g in zX.index]].mean(axis=0)

srg = set(open(f"{DATA}/SRG_list.txt").read().split())
srg_in = [g for g in srg if g in X.index]
print(f"SRG: {len(srg)} genes, {len(srg_in)} present in TCGA")

reg_avail = [g for g in M6A_REG if g in X.index]
print(f"m6A regulators available: {len(reg_avail)}")

# max |rho| with any m6A regulator, per SRG gene
print("computing co-expression ...")
reg_z = zX.loc[reg_avail]
rows = []
for g in srg_in:
    if g in reg_avail:
        continue  # a regulator itself is not a candidate target
    v = zX.loc[g]
    cors = reg_z.apply(lambda r: stats.spearmanr(r, v)[0], axis=1)
    m = cors.abs().max()
    rows.append((g, m, cors.abs().idxmax(), stats.spearmanr(v, TDS)[0], stats.spearmanr(v, TDS)[1]))
co = pd.DataFrame(rows, columns=["gene", "max_abs_rho_m6A", "top_regulator", "rho_TDS", "p_TDS"]).set_index("gene")
cand = co[co["max_abs_rho_m6A"] >= 0.4].sort_values("rho_TDS")
print(f"\ncandidates (max|rho|>=0.4 with m6A regulators): {len(cand)}")
print(cand.round(3).to_string())
cand.to_csv(f"{FIG}/candidates_SRG_x_m6A.csv")

# LASSO on TDS
from sklearn.linear_model import LassoCV
from sklearn.preprocessing import StandardScaler
cg = cand.index.tolist()
Xs = zX.loc[cg].T.values
ys = TDS.values
sc = StandardScaler()
Xs = sc.fit_transform(Xs)
lasso = LassoCV(cv=10, random_state=42, max_iter=10000).fit(Xs, ys)
coef = pd.Series(lasso.coef_, index=cg)
sel = coef[coef != 0].sort_values()
print(f"\nLASSO alpha={lasso.alpha_:.4f}, selected {len(sel)} features")
print(sel.round(4).to_string())
sel.to_csv(f"{FIG}/signature_lasso_TDS.csv")

# signature score & performance
sig = pd.Series((zX.loc[sel.index].T * sel).sum(axis=1), index=TDS.index)
r, p = stats.spearmanr(sig, TDS)
print(f"\nsignature vs TDS (TCGA, training): rho={r:.3f}, P={p:.1e}")

# BRAF-stratified check
import json
mut = json.load(open(f"{DATA}/tcga_thca_braf_ras.json"))
braf = {s[:12] for s, v in mut.items() if any(a.startswith("BRAF") for a in v)}
is_braf = pd.Series({c: c[:12] in braf for c in TDS.index})
for lab, m in [("BRAF+", is_braf), ("BRAF-", ~is_braf)]:
    r2, p2 = stats.spearmanr(sig[m], TDS[m])
    print(f"  {lab}: rho={r2:.3f} P={p2:.1e}")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
colors = ["#2e86ab" if c > 0 else "#d1495b" for c in sel]
axes[0].barh(sel.index, sel.values, color=colors, edgecolor="white")
axes[0].set_xlabel("LASSO coefficient"); axes[0].set_title(f"Stress x m6A signature ({len(sel)} genes)")
ax = axes[1]
ax.scatter(sig[is_braf], TDS[is_braf], s=8, alpha=0.5, color="#d1495b", label="BRAF+", edgecolor="none")
ax.scatter(sig[~is_braf], TDS[~is_braf], s=8, alpha=0.5, color="#2e86ab", label="BRAF-/other", edgecolor="none")
m_, b_ = np.polyfit(sig, TDS, 1)
xs = np.linspace(sig.min(), sig.max(), 30)
ax.plot(xs, m_*xs+b_, color="black", lw=1)
ax.set_xlabel("Signature score"); ax.set_ylabel("TDS")
ax.set_title(f"Signature vs TDS\nrho={r:.2f}, P={p:.1e}")
ax.legend()
plt.tight_layout(); plt.savefig(f"{FIG}/fig8_signature_TDS.png", dpi=160); plt.close()
print("\nDONE")