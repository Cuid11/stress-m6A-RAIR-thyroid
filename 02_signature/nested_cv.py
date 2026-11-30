# -*- coding: utf-8 -*-
"""Nested 10-fold CV for the stress x m6A signature (selection repeated inside each fold).
Reports pooled out-of-fold Spearman rho between LASSO-predicted score and TDS."""
import gzip, os
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LassoCV
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import KFold

DATA = r"D:\投稿\双热点基因\双热点基因\pilot分析\data"  # adjust to your local path
OUT = r"D:\投稿\双热点基因\双热点基因\pilot分析\figures"

TDS16 = ["DIO1","DIO2","DUOX1","DUOX2","FOXE1","GLIS3","NKX2-1","PAX8",
         "SLC26A4","SLC5A5","SLC5A8","TG","THRB","TPO","TSHR","TFF3"]
M6A_REG = ["METTL3","METTL14","METTL16","WTAP","KIAA1429","RBM15","RBM15B","ZC3H13","CBLL1","PCIF1",
           "FTO","ALKBH5","YTHDF1","YTHDF2","YTHDF3","YTHDC1","YTHDC2","IGF2BP1","IGF2BP2","IGF2BP3",
           "HNRNPA2B1","HNRNPC","RBMX","LRPPRC","FMR1","ELAVL1"]

with gzip.open(f"{DATA}/THCA_HiSeqV2.gz", "rt") as f:
    expr = pd.read_csv(f, sep="\t", index_col=0)
expr.index = expr.index.astype(str).str.split("|").str[0]
expr = expr[~expr.index.duplicated(keep="first")]
tumor = [c for c in expr.columns if len(c) >= 15 and c[13:15] == "01"]
X = expr[tumor]                       # genes x 505
print("tumors:", X.shape[1], flush=True)

srg = set(open(f"{DATA}/SRG_list.txt").read().split())
srg_in = [g for g in srg if g in X.index and g not in M6A_REG]
reg_avail = [g for g in M6A_REG if g in X.index]
tds_avail = [g for g in TDS16 if g in X.index]
print(f"SRG in matrix: {len(srg_in)}, regulators: {len(reg_avail)}, TDS genes: {len(tds_avail)}", flush=True)

Xv = X.values                         # genes x samples
gidx = {g: i for i, g in enumerate(X.index)}
samples = np.array(X.columns)
kf = KFold(n_splits=10, shuffle=True, random_state=42)

oof_pred = np.full(len(samples), np.nan)
oof_tds = np.full(len(samples), np.nan)
fold_ncand = []

for fold, (tr, te) in enumerate(kf.split(samples), 1):
    # gene-wise z parameters from TRAINING fold only
    mu = Xv[:, tr].mean(axis=1, keepdims=True)
    sd = Xv[:, tr].std(axis=1, keepdims=True)
    sd[sd == 0] = 1.0
    ztr = (Xv[:, tr] - mu) / sd
    zte = (Xv[:, te] - mu) / sd

    ri = [gidx[g] for g in reg_avail]
    ti = [gidx[g] for g in tds_avail]
    tds_tr = ztr[ti].mean(axis=0)
    tds_te = zte[ti].mean(axis=0)

    # candidate selection INSIDE the training fold
    reg_z = ztr[ri]                                  # 27 x ntr
    cand = []
    for g in srg_in:
        v = ztr[gidx[g]]
        best = 0.0
        for r in reg_z:
            rho = stats.spearmanr(r, v)[0]
            if abs(rho) > best:
                best = abs(rho)
        if best >= 0.4:
            cand.append(g)
    fold_ncand.append(len(cand))

    if len(cand) < 2:
        continue
    ci = [gidx[g] for g in cand]
    Xtr = ztr[ci].T                                  # ntr x k
    Xte = zte[ci].T
    sc = StandardScaler()
    Xtr = sc.fit_transform(Xtr)
    Xte = sc.transform(Xte)
    lasso = LassoCV(cv=10, random_state=42, max_iter=20000, n_jobs=-1)
    lasso.fit(Xtr, tds_tr)
    oof_pred[te] = lasso.predict(Xte)
    oof_tds[te] = tds_te
    print(f"fold {fold}: {len(cand)} candidates, {int((lasso.coef_ != 0).sum())} nonzero", flush=True)

mask = ~np.isnan(oof_pred)
rho, p = stats.spearmanr(oof_pred[mask], oof_tds[mask])
print(f"\nNested 10-fold CV: candidates per fold {min(fold_ncand)}-{max(fold_ncand)}")
print(f"Pooled out-of-fold Spearman rho = {rho:.3f} (P = {p:.2e}, n = {mask.sum()})")

pd.DataFrame({
    "metric": ["oof_rho", "oof_p", "n", "cand_min", "cand_max"],
    "value": [rho, p, int(mask.sum()), min(fold_ncand), max(fold_ncand)],
}).to_csv(os.path.join(OUT, "nested_cv_results.csv"), index=False)
print("written: nested_cv_results.csv")
