"""Diffusion pseudotime analysis of thyrocytes (GSE184362), Figure S2.

Subsamples 20,000 thyrocytes (seed 42), recomputes PCA/neighbors on the subset,
runs diffusion maps + DPT rooted at the cell with maximal TDS, and correlates
pseudotime with TDS and the signature score.

Input:  gse184362_processed.h5ad (annotated matrix with celltype, TDS, sig_score)
Output: dpt_thyrocyte.csv, figS_dpt_thyrocyte.png
"""
import sys
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

H5AD = sys.argv[1] if len(sys.argv) > 1 else "gse184362_processed.h5ad"
OUT = sys.argv[2] if len(sys.argv) > 2 else "."
sc.settings.verbosity = 0

d = sc.read_h5ad(H5AD)
th = d[d.obs.celltype == "Thyrocyte"].copy()
rng = np.random.default_rng(42)
th = th[rng.choice(th.shape[0], size=min(20000, th.shape[0]), replace=False)].copy()

sc.pp.normalize_total(th, target_sum=1e4)
sc.pp.log1p(th)
sc.pp.highly_variable_genes(th, n_top_genes=2000)
sc.pp.pca(th, n_comps=30)
sc.pp.neighbors(th, n_neighbors=15)
sc.tl.diffmap(th)
th.uns["iroot"] = int(np.argmax(th.obs["TDS"].values))
sc.tl.dpt(th, n_dcs=10)
sc.tl.umap(th)

pt = th.obs["dpt_pseudotime"].values
m = ~np.isnan(pt)
for col in ["TDS", "sig_score"]:
    r, p = spearmanr(pt[m], th.obs[col].values[m])
    print(f"dpt vs {col}: rho={r:+.3f}, P={p:.2e}")

th.obs[["dpt_pseudotime", "TDS", "sig_score", "tissue", "patient"]].to_csv(
    f"{OUT}/dpt_thyrocyte.csv")

fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
um = th.obsm["X_umap"]
s1 = axes[0].scatter(um[:, 0], um[:, 1], c=pt, s=1.5, cmap="viridis", rasterized=True)
axes[0].set_title("Diffusion pseudotime (root = max TDS)")
axes[0].set_xlabel("UMAP1"); axes[0].set_ylabel("UMAP2")
plt.colorbar(s1, ax=axes[0], label="dpt")
for ax, col, lab, cmap in [(axes[1], "TDS", "Thyroid differentiation score (TDS)", "magma"),
                           (axes[2], "sig_score", "m6A-coupled signature score", "cividis")]:
    s2 = ax.scatter(um[:, 0], um[:, 1], c=th.obs[col].values, s=1.5, cmap=cmap,
                    rasterized=True)
    r, p = spearmanr(pt[m], th.obs[col].values[m])
    ax.set_title(f"{lab}\nrho(dpt) = {r:+.2f}, P = {p:.1e}")
    ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2")
    plt.colorbar(s2, ax=ax, label=col)
plt.tight_layout()
plt.savefig(f"{OUT}/figS_dpt_thyrocyte.png", dpi=180)
print("Figure S2 saved")
