# -*- coding: utf-8 -*-
"""TDS-matched permutation control (specificity test, narrative option B(i)).

For each of the 145 SRG genes, draw a random non-SRG, non-regulator gene from
the SAME |Spearman rho with TDS| stratum, then run the identical pipeline
(screen |rho|>=0.4 vs m6A regulators -> LassoCV vs TDS). B=200 replicates.
Result: matched-permutation P=0.78 -> the m6A coupling is NOT stress-specific;
the manuscript therefore frames the signature as a dedifferentiation-coupled
co-expression program seeded from a hypothesis-motivated gene pool.
"""
import gzip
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
zX = expr[tumor]
zX = zX.sub(zX.mean(axis=1), axis=0).div(zX.std(axis=1), axis=0)
TDS = zX.loc[[g for g in TDS16 if g in zX.index]].mean(axis=0)

srg = set(open(f"{DATA}/SRG_list.txt").read().split())
reg_avail = [g for g in M6A_REG if g in zX.index]
srg_in = [g for g in srg if g in zX.index and g not in reg_avail]

print("computing |rho_TDS| for all genes (vectorized) ...", flush=True)
vals = zX.values
tds_v = TDS.values
rk_g = stats.rankdata(vals, axis=1)
rk_t = stats.rankdata(tds_v)
rg = rk_g - rk_g.mean(axis=1, keepdims=True)
rt = rk_t - rk_t.mean()
rho_tds = pd.Series((rg @ rt) / (np.linalg.norm(rg, axis=1) * np.linalg.norm(rt)), index=zX.index)
abs_rho = rho_tds.abs()

bins = pd.qcut(abs_rho, 20, labels=False, duplicates="drop")
pool_mask = (~zX.index.isin(srg)) & (~zX.index.isin(reg_avail))

rng = np.random.default_rng(42)

def matched_set():
    out = []
    for g in srg_in:
        b = bins.loc[g]
        cand = zX.index[(bins == b) & pool_mask]
        out.append(rng.choice(cand))
    return list(out)

def pipeline_rho(gene_set):
    rows = []
    reg_z = zX.loc[reg_avail]
    for g in gene_set:
        if g not in zX.index:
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

real_rho, real_ncand = pipeline_rho(srg_in)
print(f"real SRG pipeline: rho={real_rho:.3f}, candidates={real_ncand}", flush=True)

B = 200
null = []
for b in range(B):
    r, n = pipeline_rho(matched_set())
    null.append((r, n))
    if (b + 1) % 20 == 0:
        print(f"matched perm {b+1}/{B}", flush=True)
null = pd.DataFrame(null, columns=["rho", "n_cand"]).dropna()
p_perm = (np.sum(null.rho >= real_rho) + 1) / (len(null) + 1)
print(f"\nTDS-matched null: median={null.rho.median():.3f}, 95th={null.rho.quantile(0.95):.3f}, max={null.rho.max():.3f}")
print(f"real rho={real_rho:.3f}, matched-permutation P={p_perm:.4f} (B={len(null)})")

null.assign(pipeline="tds_matched").to_csv(f"{FIG}/permutation_matched_null.csv", index=False)
with open(f"{FIG}/permutation_matched_summary.txt", "w") as fh:
    fh.write(f"real rho={real_rho:.4f}, candidates={real_ncand}\n")
    fh.write(f"matched null B={len(null)}, median={null.rho.median():.4f}, q95={null.rho.quantile(0.95):.4f}, max={null.rho.max():.4f}\n")
    fh.write(f"matched-permutation P={p_perm:.4f}\n")
print("DONE", flush=True)
