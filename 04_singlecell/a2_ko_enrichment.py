# -*- coding: utf-8 -*-
"""A2 downstream: do in-silico KOs of m6A regulators preferentially deregulate
the thyroid differentiation program (TDS16) and the 47-gene signature?

For each KO (IGF2BP2, IGF2BP3, FTO, ALKBH5), rank all genes by scTenifoldKnk
differential-regulation Z; test TDS16 / signature enrichment by Wilcoxon
rank-sum (one-sided: higher Z = more deregulated) and report gene ranks.

Outputs: figures/figS6_insilico_ko.png, figures/table_a2_ko_enrichment.csv
"""
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FIG = "pilot分析/figures"
TDS16 = ["DIO1","DIO2","DUOX1","DUOX2","FOXE1","GLIS3","NKX2-1","PAX8",
         "SLC26A4","SLC5A5","SLC5A8","TG","THRB","TPO","TSHR","TFF3"]
sig47 = pd.read_csv(f"{FIG}/signature_lasso_TDS.csv", index_col=0).index.tolist()
KOS = ["IGF2BP2", "IGF2BP3", "FTO", "ALKBH5"]

rows = []
res = {}
for ko in KOS:
    df = pd.read_csv(f"pilot分析/data/a2_ko_{ko}.csv")
    df = df.drop_duplicates("gene").set_index("gene")
    res[ko] = df
    z = df.Z
    for label, geneset in [("TDS16", TDS16), ("signature47", sig47)]:
        gs = [g for g in geneset if g in z.index]
        z_in = z[gs].values
        z_out = z[[g for g in z.index if g not in set(gs) and g != ko]].values
        u, p = stats.mannwhitneyu(z_in, z_out, alternative="greater")
        medrank = z.rank(ascending=False)[gs].median()
        rows.append(dict(KO=ko, geneset=label, n_genes=len(gs),
                         median_Z=np.median(z_in), median_Z_rest=np.median(z_out),
                         wilcoxon_P=p, median_rank=medrank, n_total=len(z)))
        print(f"{ko:9s} {label:12s}: median Z={np.median(z_in):+.2f} "
              f"(rest {np.median(z_out):+.2f}), Wilcoxon P={p:.3g}, "
              f"median rank {medrank:.0f}/{len(z)}")
    # where do key genes sit?
    top = df.sort_values("Z", ascending=False)
    for g in ["SLC5A5", "PAX8", "TG", "TSHR"]:
        if g in top.index:
            r = int((top.Z.rank(ascending=False))[g])
            zz = top.loc[g, "Z"]; pa = top.loc[g, "p.adj"]
            print(f"    {ko} -> {g}: Z={zz:+.2f}, rank {r}/{len(top)}, "
                  f"FDR={pa:.2g}")
tab = pd.DataFrame(rows)
tab.to_csv(f"{FIG}/table_a2_ko_enrichment.csv", index=False)

# ---- figure: Z distributions of TDS16 vs rest per KO ----
fig, axes = plt.subplots(1, 4, figsize=(14, 3.6), sharey=True)
for ax, ko in zip(axes, KOS):
    df = res[ko]
    z = df.Z
    gs = [g for g in TDS16 if g in z.index]
    ax.hist(z[[g for g in z.index if g not in set(gs)]], bins=60,
            color="#d9d9d9", edgecolor="none", density=True)
    for g in gs:
        ax.axvline(z[g], color="#cb181d", lw=1, alpha=0.75)
    row = tab[(tab.KO == ko) & (tab.geneset == "TDS16")].iloc[0]
    ax.set_title(f"{ko} KO\nTDS16 Wilcoxon P={row.wilcoxon_P:.2g}", fontsize=9.5)
    ax.set_xlabel("differential-regulation Z")
    if ko == "IGF2BP2":
        ax.set_ylabel("density")
    # annotate a few TDS genes
    for g in ["SLC5A5", "PAX8", "TG"]:
        if g in z.index:
            ax.annotate(g, (z[g], 0), textcoords="offset points",
                        xytext=(0, 4), fontsize=6.5, rotation=90,
                        color="#7d2a28")
plt.suptitle("In-silico knockout (scTenifoldKnk, 5,000 thyrocytes): red lines = "
             "16 thyroid-differentiation genes", fontsize=10)
plt.tight_layout()
plt.savefig(f"{FIG}/figS6_insilico_ko.png", dpi=180)
print("DONE")
