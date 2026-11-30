# -*- coding: utf-8 -*-
"""Permutation control + GEO probe coverage report.

A. Permutation: repeat the full pipeline with B random 145-gene sets drawn from
   the TCGA genome (screen |rho|>=0.4 vs m6A regulators -> LassoCV vs TDS).
   Compare the real SRG-based training rho against the null distribution.
B. GEO coverage: report how many of the 16 TDS genes and 47 signature genes
   have probe coverage in GSE151179 (Clariom S Human).
"""
import gzip, os, json, re
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LassoCV
from sklearn.preprocessing import StandardScaler

DATA = r"D:\投稿\双热点基因\双热点基因\pilot分析\data"
FIG = r"D:\投稿\双热点基因\双热点基因\pilot分析\figures"
TDS16 = ["DIO1","DIO2","DUOX1","DUOX2","FOXE1","GLIS3","NKX2-1","PAX8",
         "SLC26A4","SLC5A5","SLC5A8","TG","THRB","TPO","TSHR","TFF3"]
M6A_REG = ["METTL3","METTL14","METTL16","WTAP","KIAA1429","RBM15","RBM15B","ZC3H13","CBLL1","PCIF1",
           "FTO","ALKBH5","YTHDF1","YTHDF2","YTHDF3","YTHDC1","YTHDC2","IGF2BP1","IGF2BP2","IGF2BP3",
           "HNRNPA2B1","HNRNPC","RBMX","LRPPRC","FMR1","ELAVL1"]

print("loading TCGA ...", flush=True)
with gzip.open(f"{DATA}/THCA_HiSeqV2.gz", "rt") as f:
    expr = pd.read_csv(f, sep="\t", index_col=0)
expr.index = expr.index.astype(str).str.split("|").str[0]
expr = expr[~expr.index.duplicated(keep="first")]
tumor = [c for c in expr.columns if len(c) >= 15 and c[13:15] == "01"]
X = expr[tumor]
zX = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1), axis=0)
TDS = zX.loc[[g for g in TDS16 if g in zX.index]].mean(axis=0)

srg = set(open(f"{DATA}/SRG_list.txt").read().split())
reg_avail = [g for g in M6A_REG if g in zX.index]
print(f"m6A regulators available: {len(reg_avail)}/{len(M6A_REG)}")

reg_z = zX.loc[reg_avail]
pool = [g for g in zX.index if g not in reg_avail]

def pipeline_rho(gene_set):
    """screen |rho|>=0.4 with regulators -> LassoCV -> training rho with TDS."""
    rows = []
    for g in gene_set:
        if g in reg_avail or g not in zX.index:
            continue
        v = zX.loc[g].values
        cors = reg_z.apply(lambda r: stats.spearmanr(r.values, v)[0], axis=1)
        if cors.abs().max() >= 0.4:
            rows.append(g)
    if len(rows) < 10:
        return np.nan, len(rows)
    Xs = StandardScaler().fit_transform(zX.loc[rows].T.values)
    lasso = LassoCV(cv=10, random_state=42, max_iter=10000).fit(Xs, TDS.values)
    coef = pd.Series(lasso.coef_, index=rows)
    sel = coef[coef != 0]
    if len(sel) == 0:
        return np.nan, len(rows)
    sig = (zX.loc[sel.index].T * sel).sum(axis=1)
    return stats.spearmanr(sig, TDS)[0], len(rows)

# real pipeline
srg_in = [g for g in srg if g in zX.index]
real_rho, real_ncand = pipeline_rho(srg_in)
print(f"real SRG pipeline: rho={real_rho:.3f}, candidates={real_ncand}", flush=True)

# permutations
rng = np.random.default_rng(42)
B = 200
null = []
for b in range(B):
    gs = rng.choice(pool, size=len(srg_in), replace=False).tolist()
    r, n = pipeline_rho(gs)
    null.append((r, n))
    if (b + 1) % 20 == 0:
        print(f"perm {b+1}/{B}", flush=True)
null = pd.DataFrame(null, columns=["rho", "n_cand"]).dropna()
p_perm = (np.sum(null.rho >= real_rho) + 1) / (len(null) + 1)
print(f"\nnull distribution: median={null.rho.median():.3f}, 95th={null.rho.quantile(0.95):.3f}, max={null.rho.max():.3f}")
print(f"real rho={real_rho:.3f}, permutation P={p_perm:.4f} (B={len(null)})")
null.assign(pipeline="random").to_csv(f"{FIG}/permutation_null.csv", index=False)
with open(f"{FIG}/permutation_summary.txt", "w") as fh:
    fh.write(f"real rho={real_rho:.4f}, candidates={real_ncand}\n")
    fh.write(f"null B={len(null)}, median={null.rho.median():.4f}, q95={null.rho.quantile(0.95):.4f}, max={null.rho.max():.4f}\n")
    fh.write(f"permutation P={p_perm:.4f}\n")

# ---------- GEO probe coverage ----------
probe2sym = json.load(open(f"{DATA}/probe2symbol.json"))
probe_genes = set(probe2sym.values())
coef = pd.read_csv(f"{FIG}/signature_lasso_TDS.csv", index_col=0).iloc[:, 0]
tds_hit = [g for g in TDS16 if g in probe_genes]
sig_hit = [g for g in coef.index if g in probe_genes]
print(f"\nGEO (Clariom S) coverage: TDS {len(tds_hit)}/16, signature {len(sig_hit)}/{len(coef)}")
print("TDS missing:", [g for g in TDS16 if g not in probe_genes])
print("signature missing:", [g for g in coef.index if g not in probe_genes])
with open(f"{FIG}/geo_coverage.txt", "w") as fh:
    fh.write(f"TDS {len(tds_hit)}/16 hit: {tds_hit}\n")
    fh.write(f"TDS missing: {[g for g in TDS16 if g not in probe_genes]}\n")
    fh.write(f"signature {len(sig_hit)}/{len(coef)} hit\n")
    fh.write(f"signature missing: {[g for g in coef.index if g not in probe_genes]}\n")
print("DONE", flush=True)
