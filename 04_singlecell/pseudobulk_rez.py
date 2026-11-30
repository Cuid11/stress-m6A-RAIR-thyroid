# -*- coding: utf-8 -*-
"""Single-cell pseudobulk + within-thyrocyte re-z sensitivity.
(1) pseudobulk: aggregate sig_score/TDS by sample and patient,
    Spearman + permutation P + bootstrap 95% CI — removes cell-level pseudoreplication.
(2) re-z within thyrocytes only: recompute per-gene z inside the thyrocyte
    compartment, re-derive signature score and TDS, re-test rho and tissue gradient."""
import numpy as np
import pandas as pd
from scipy import stats

BASE = r"D:\投稿\双热点基因\双热点基因\pilot分析"  # adjust to your local path
scores = pd.read_csv(f"{BASE}/data/gse184362_scores.csv")
thy = scores[scores.celltype == "Thyrocyte"].copy()
print(f"thyrocytes: {len(thy)}, samples: {thy['sample'].nunique()}, patients: {thy['patient'].nunique()}", flush=True)

rng = np.random.default_rng(42)

def spearman_perm(x, y, n_perm=10000):
    rho, _ = stats.spearmanr(x, y)
    cnt = 0
    for _ in range(n_perm):
        if abs(stats.spearmanr(x, rng.permutation(y))[0]) >= abs(rho):
            cnt += 1
    return rho, (cnt + 1) / (n_perm + 1)

def boot_ci(x, y, n_boot=5000):
    n = len(x); rs = []
    idx = np.arange(n)
    for _ in range(n_boot):
        b = rng.choice(idx, n, replace=True)
        rs.append(stats.spearmanr(x[b], y[b])[0])
    return np.percentile(rs, [2.5, 97.5])

out = []
for unit in ["sample", "patient"]:
    pb = thy.groupby(unit)[["sig_score", "TDS"]].mean()
    rho, p_perm = spearman_perm(pb.sig_score.values, pb.TDS.values)
    ci = boot_ci(pb.sig_score.values, pb.TDS.values)
    print(f"pseudobulk by {unit} (n={len(pb)}): rho={rho:.3f}, permutation P={p_perm:.4f}, 95% CI [{ci[0]:.2f}, {ci[1]:.2f}]", flush=True)
    out.append(dict(unit=unit, n=len(pb), rho=rho, p_perm=p_perm, ci_lo=ci[0], ci_hi=ci[1]))
    pb.to_csv(f"{BASE}/data/gse184362_pseudobulk_by_{unit}.csv")

# ---- within-thyrocyte re-z sensitivity ----
import anndata as ad
sig = pd.read_csv(f"{BASE}/figures/signature_lasso_TDS.csv", index_col=0)
TDS16 = ['DIO1','DIO2','DUOX1','DUOX2','FOXE1','GLIS3','NKX2-1','PAX8',
         'SLC26A4','SLC5A5','SLC5A8','TG','THRB','TPO','TSHR','TFF3']
print("loading h5ad (backed)...", flush=True)
a = ad.read_h5ad(f"{BASE}/data/gse184362_processed.h5ad", backed="r")
genes = [g for g in list(sig.index) + TDS16 if g in a.var_names]
thy_mask = (a.obs["celltype"] == "Thyrocyte").values
sub = a[thy_mask, genes].to_memory()
X = sub.X
if hasattr(X, "toarray"):
    X = X.toarray()
X = np.asarray(X, dtype=np.float64)
mu = X.mean(axis=0); sd = X.std(axis=0); sd[sd == 0] = 1
Z = (X - mu) / sd
gcol = {g: i for i, g in enumerate(genes)}
sig_use = sig.loc[[g for g in sig.index if g in gcol]]
sig_z = (Z[:, [gcol[g] for g in sig_use.index]] * sig_use.iloc[:, 0].values).sum(axis=1)
tds_use = [g for g in TDS16 if g in gcol]
tds_z = Z[:, [gcol[g] for g in tds_use]].mean(axis=1)
rho2, _ = stats.spearmanr(sig_z, tds_z)
print(f"within-thyrocyte re-z: rho={rho2:.3f} (n={len(sig_z)})", flush=True)
# tissue gradient
obs = sub.obs.copy()
obs["sig_z"] = sig_z; obs["tds_z"] = tds_z
grad = obs.groupby("tissue")[["sig_z", "tds_z"]].median().reindex(["P", "T", "LN", "SC"]).dropna(how="all")
print("tissue gradient (median, re-z within thyrocytes):", flush=True)
print(grad.round(3).to_string(), flush=True)
grad.to_csv(f"{BASE}/data/gse184362_thyrocyte_rez_gradient.csv")

pd.DataFrame(out).to_csv(f"{BASE}/data/gse184362_pseudobulk_results.csv", index=False)
with open(f"{BASE}/data/gse184362_rez_rho.txt", "w") as f:
    f.write(f"within_thyrocyte_rez_rho={rho2:.4f}\nn={len(sig_z)}\n")
print("written: pseudobulk + re-z results", flush=True)
