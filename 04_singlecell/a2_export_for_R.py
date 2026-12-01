# -*- coding: utf-8 -*-
"""Export thyrocyte submatrix (CP10k scale) for scTenifoldKnk in R."""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmwrite

a = ad.read_h5ad("pilot分析/data/gse184362_processed.h5ad", backed="r")
thy_mask = (a.obs["celltype"] == "Thyrocyte").values
print("loading thyrocytes...", flush=True)
sub = a[thy_mask, :].to_memory()          # AnnData in memory
raw = sub.raw
genes = np.array(raw.var_names)
X = raw.X
if not sp.issparse(X):
    X = sp.csr_matrix(X)
else:
    X = X.tocsr()
print("raw matrix:", X.shape, flush=True)

sig47 = pd.read_csv("pilot分析/figures/signature_lasso_TDS.csv", index_col=0).index.tolist()
TDS16 = ["DIO1","DIO2","DUOX1","DUOX2","FOXE1","GLIS3","NKX2-1","PAX8",
         "SLC26A4","SLC5A5","SLC5A8","TG","THRB","TPO","TSHR","TFF3"]
M6A27 = ["METTL3","METTL14","METTL16","WTAP","VIRMA","RBM15","RBM15B","ZC3H13",
         "CBLL1","PCIF1","FTO","ALKBH5","YTHDF1","YTHDF2","YTHDF3","YTHDC1",
         "YTHDC2","IGF2BP1","IGF2BP2","IGF2BP3","HNRNPA2B1","HNRNPC","HNRNPG",
         "RBMX","LRPPRC","FMR1","ELAVL1"]
must = list(dict.fromkeys(sig47 + TDS16 + M6A27))

mu = np.asarray(X.mean(axis=0)).ravel()
mu2 = np.asarray(X.multiply(X).mean(axis=0)).ravel()
var = mu2 - mu**2
top = set(genes[np.argsort(-var)[:3000]])
keep = sorted(top | (set(must) & set(genes)))
gidx = [i for i, g in enumerate(genes) if g in set(keep)]
gset = [genes[i] for i in gidx]
print("genes kept:", len(gset), flush=True)

rng = np.random.default_rng(42)
idx = np.sort(rng.choice(X.shape[0], 5000, replace=False))
M = X[idx][:, gidx].copy()
M.data = np.expm1(M.data)   # log(CP10k+1) -> CP10k
print("export:", M.shape, flush=True)
with open("pilot分析/data/a2_thyrocytes.mtx", "wb") as fh:
    mmwrite(fh, sp.coo_matrix(M))  # cells x genes; file object avoids non-ASCII path bug
with open("pilot分析/data/a2_genes.txt", "w") as f:
    f.write("\n".join(gset))
with open("pilot分析/data/a2_cells.txt", "w") as f:
    f.write("\n".join(str(i) for i in idx))
print("exported", flush=True)
