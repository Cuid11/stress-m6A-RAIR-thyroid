# -*- coding: utf-8 -*-
"""A3: LINCS drug repurposing for the m6A-coupled thyroid signature.

Query = genes differentially expressed between TCGA-THCA tumors in the top vs
bottom quartile of the 47-gene signature score (L1000 space, top 150 up/down).
Reversal logic: compounds whose DOWN signature overlaps signature-HIGH up-genes,
or whose UP signature overlaps signature-HIGH down-genes, are candidates that
reverse the high-signature (dedifferentiated) state.

Outputs (pilot分析/figures/):
  lincs_thyroid_reversal_by_term.csv
  lincs_thyroid_reversal_by_compound.csv
  figS4_lincs_reversal.png
"""
import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = r"D:\投稿\双热点基因\双热点基因"
FIG = os.path.join(BASE, "pilot分析", "figures")

# ---- TCGA signature-high vs low DEGs ----
import gzip
with gzip.open(os.path.join(BASE, "pilot分析", "data", "THCA_HiSeqV2.gz"), "rt") as f:
    expr = pd.read_csv(f, sep="\t", index_col=0)
expr.index = expr.index.astype(str).str.split("|").str[0]
expr = expr[~expr.index.duplicated(keep="first")]
tumor = [c for c in expr.columns if len(c) >= 15 and c[13:15] == "01"]
X = expr[tumor]
zX = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1), axis=0)
sig = pd.read_csv(os.path.join(FIG, "signature_lasso_TDS.csv"),
                  index_col=0).iloc[:, 0]
score = (zX.loc[sig.index].T * sig).sum(axis=1)
q25, q75 = score.quantile([0.25, 0.75])
lo = score[score <= q25].index
hi = score[score >= q75].index
print(f"signature-high n={len(hi)}, signature-low n={len(lo)}")

# per-gene t-test high vs low (on log2-scale expression)
sub = X.loc[:, list(hi) + list(lo)]
gm_hi = sub[list(hi)].mean(axis=1)
gm_lo = sub[list(lo)].mean(axis=1)
logfc = gm_hi - gm_lo
t, p = stats.ttest_ind(sub[list(hi)], sub[list(lo)], axis=1,
                       equal_var=False, nan_policy="omit")
deg = pd.DataFrame({"gene": sub.index, "logFC": logfc, "t": t, "p": p})
deg = deg.dropna()
deg["FDR"] = stats.false_discovery_control(deg.p)
print("DEGs FDR<0.05:", (deg.FDR < 0.05).sum())

def load_gmt(path):
    lib = {}
    with open(path, encoding="utf-8", errors="ignore") as f:
        for line in f:
            ps = line.rstrip("\n").split("\t")
            if len(ps) >= 3:
                lib[ps[0]] = set(x for x in ps[2:] if x)
    return lib

_lib_tmp = load_gmt(os.path.join(BASE, "data", "lincs_chem_up.gmt"))
L1000 = set().union(*_lib_tmp.values())
sigd = deg[deg.FDR < 0.05]
up = sigd[(sigd.logFC > 0) & sigd.gene.isin(L1000)].sort_values("t", ascending=False)
dn = sigd[(sigd.logFC < 0) & sigd.gene.isin(L1000)].sort_values("t")
UP = set(up.head(150).gene); DN = set(dn.head(150).gene)
print(f"query (L1000 space): UP {len(UP)}, DN {len(DN)}")

def fisher_enrich(query, lib, universe):
    res, terms = [], []
    N, n = len(universe), len(query & universe)
    for term, genes in lib.items():
        g = genes & universe
        if len(g) < 5:
            continue
        k = len(query & g)
        if k == 0:
            continue
        odds, pv = stats.fisher_exact(
            [[k, n - k], [len(g) - k, N - n - len(g) + k]],
            alternative="greater")
        terms.append(term)
        res.append((odds, k, len(g), pv, ",".join(sorted(query & g))))
    df = pd.DataFrame(res, columns=["odds", "k", "gsize", "p", "genes"],
                      index=terms)
    df["FDR"] = stats.false_discovery_control(df.p)
    return df.sort_values("p")

frames = []
for libname, query, direction in [
        ("lincs_chem_down.gmt", UP, "reverses_UP"),
        ("lincs_chem_up.gmt", DN, "reverses_DN")]:
    lib = load_gmt(os.path.join(BASE, "data", libname))
    universe = set().union(*lib.values()) | UP | DN
    df = fisher_enrich(query, lib, universe)
    df["direction"] = direction
    frames.append(df.reset_index(names="term"))
    print(f"{direction}: FDR<0.05 terms: {(df.FDR < 0.05).sum()}")
res = pd.concat(frames)

# parse compound name: "CPC001 HA1E 24H-hemado-10.0" -> hemado
import re
def parse_cpd(term):
    m = re.match(r"^\S+\s+\S+\s+\d+H-(.+)-[\d.]+$", term)
    return m.group(1).strip().lower() if m else term.strip().lower()
res["compound"] = res.term.map(parse_cpd)
res.to_csv(os.path.join(FIG, "lincs_thyroid_reversal_by_term.csv"), index=False)

cpd = (res.groupby("compound")
       .agg(best_p=("p", "min"), min_FDR=("FDR", "min"),
            n_sig_terms=("FDR", lambda s: (s < 0.05).sum()),
            n_terms=("p", "size"), max_k=("k", "max"),
            directions=("direction", lambda s: ",".join(sorted(set(s)))))
       .sort_values(["min_FDR", "best_p"]))
cpd.to_csv(os.path.join(FIG, "lincs_thyroid_reversal_by_compound.csv"))
print("\ntop compounds (by min FDR):")
print(cpd.head(20).to_string())

# known redifferentiation / MAPK / m6A-relevant drugs watchlist
watch = ["trametinib", "selumetinib", "cobimetinib", "dabrafenib",
         "vemurafenib", "sorafenib", "lenvatinib", "pazopanib",
         "vorinostat", "panobinostat", "entinostat", "decitabine",
         "azacitidine", "meformin", "metformin", "pioglitazone",
         "rosiglitazone", "all-trans retinoic acid", "tretinoin",
         "ruxolitinib", "tofacitinib", "bortezomib", "digoxin"]
hit = cpd[cpd.index.isin(watch)]
print("\nwatchlist hits:")
print(hit.to_string() if len(hit) else "  (none)")

# figure: top reversal compounds
top = cpd[cpd.min_FDR < 0.05].head(15)
fig, ax = plt.subplots(figsize=(7.5, 4.8))
y = np.arange(len(top))[::-1]
ax.barh(y, -np.log10(top.min_FDR), color="#2e86ab")
ax.set_yticks(y)
ax.set_yticklabels(top.index, fontsize=9)
ax.set_xlabel("-log10(min FDR) across perturbation terms")
ax.set_title("LINCS L1000 reversal candidates for the\n"
             "signature-high (dedifferentiated) state", fontsize=10)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "figS4_lincs_reversal.png"), dpi=180)
print("\nDONE")
