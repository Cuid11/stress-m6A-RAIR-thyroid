"""Orthogonal m6A-target evidence for the 47-gene signature from RM2Target v2.0.

Queries the RM2Target browse API (http://rm2target.canceromics.org) for every
signature gene (Homo sapiens, m6A), classifies associations into validated /
binding / perturbation tiers, tests enrichment of CLIP-tier targets against the
TCGA-THCA background (hypergeometric), and draws the evidence heatmap
(Figure S1).

Inputs:
  <figdir>/signature_lasso_TDS.csv   47-gene LASSO signature (index = symbol)
  <tcga>/THCA_HiSeqV2.gz             TCGA-THCA expression (for background genes)
Outputs:
  signature47_all_evidence.csv       raw per-association API records
  rm2target_signature_summary.csv    per-gene tier counts (Table S1)
  rm2target_clip_signature_pivot.csv gene x WER CLIP dataset counts
  figS_rm2target_evidence_heatmap.png
"""
import sys, time, json
import pandas as pd
import numpy as np

FIG = sys.argv[1] if len(sys.argv) > 1 else "../figures"
TCGA = sys.argv[2] if len(sys.argv) > 2 else "../data"
API = "http://rm2target.canceromics.org/api/browse/listResult"

M6A27 = ["METTL3", "METTL14", "METTL16", "WTAP", "VIRMA", "RBM15", "RBM15B",
         "ZC3H13", "CBLL1", "PCIF1", "FTO", "ALKBH5", "YTHDF1", "YTHDF2",
         "YTHDF3", "YTHDC1", "YTHDC2", "IGF2BP1", "IGF2BP2", "IGF2BP3",
         "HNRNPA2B1", "HNRNPC", "HNRNPG", "RBMX", "LRPPRC", "FMR1", "ELAVL1"]

import requests, gzip
from scipy.stats import hypergeom

sig = pd.read_csv(f"{FIG}/signature_lasso_TDS.csv", index_col=0)
genes = [g.upper() for g in sig.index]

rows = []
for g in genes:
    body = {"modifications": ["m6A"], "organisms": ["Homo sapiens"],
            "targetGene": g, "hasCountTotal": True, "pageSize": 500, "pageNo": 1}
    for _ in range(3):
        try:
            j = requests.post(API, json=body, timeout=30).json()
            if j.get("code") == 200:
                for rec in j["data"]["result"] or []:
                    rec["sig_gene"] = g
                    rows.append(rec)
                break
        except Exception:
            time.sleep(2)
df = pd.DataFrame(rows)
df.to_csv(f"{FIG}/signature47_all_evidence.csv", index=False)
print("associations:", len(df), "| genes covered:", df.sig_gene.nunique())

# per-gene summary restricted to the 27 studied regulators (Table S1)
df27 = df[df.werName.isin(M6A27)]
summ = df27.groupby("sig_gene").agg(
    n_wer=("werName", "nunique"),
    validated=("validatedCount", "sum"),
    binding=("bindingCount", "sum"),
    perturbation=("perturbationCount", "sum")).reset_index()
summ.to_csv(f"{FIG}/rm2target_signature_summary.csv", index=False)

# enrichment of CLIP-tier binding vs TCGA background (needs Binding_CLIP hg38 CSV
# downloaded from http://rm2target.canceromics.org/download/Binding_Homo_sapiens_m6A.zip)
with gzip.open(f"{TCGA}/THCA_HiSeqV2.gz", "rt") as f:
    bg = set(x.split("|")[0].upper()
             for x in pd.read_csv(f, sep="\t", usecols=[0]).iloc[:, 0])
try:
    clip = pd.read_csv("Binding_CLIP_hg38_Homo_sapiens_m6A.csv",
                       usecols=["wer", "target_gene"])
    clip["tg"] = clip.target_gene.str.upper()
    sub = clip[clip.wer.isin(M6A27)]
    N = len(bg)
    M = len(set(sub.tg) & bg)
    k = len(set(genes) & set(sub.tg))
    p = hypergeom.sf(k - 1, N, M, 47)
    print(f"CLIP enrichment: {k}/47 vs expected {47 * M / N:.1f} "
          f"(M={M} targets in N={N} background), P={p:.3g}")
except FileNotFoundError:
    print("Binding_CLIP_hg38 CSV not found; download it for the enrichment test.")

# heatmap (Figure S1)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

# 19 regulators with CLIP-tier records for the signature (columns of
# rm2target_clip_signature_pivot.csv)
wers = ["METTL3", "METTL14", "WTAP", "RBM15", "RBMX", "FTO", "ALKBH5",
        "YTHDF1", "YTHDF2", "YTHDF3", "YTHDC1", "YTHDC2", "IGF2BP1",
        "IGF2BP2", "IGF2BP3", "HNRNPA2B1", "HNRNPC", "FMR1", "ELAVL1"]
M = np.zeros((len(sig), len(wers)))
for i, g in enumerate(sig.index):
    s = df[df.sig_gene == g.upper()]
    for j, w in enumerate(wers):
        sw = s[s.werName == w]
        if len(sw) == 0:
            continue
        if sw.validatedCount.sum() > 0:
            M[i, j] = 3
        elif sw.perturbationCount.sum() > 0:
            M[i, j] = 2
        elif sw.bindingCount.sum() > 0:
            M[i, j] = 1
fig, ax = plt.subplots(figsize=(10.5, 10.5))
cmap = ListedColormap(["#f2f2f2", "#9ecae1", "#4292c6", "#cb181d"])
ax.imshow(M, aspect="auto", cmap=cmap, vmin=0, vmax=3)
ax.set_xticks(range(len(wers)))
ax.set_xticklabels(wers, rotation=45, ha="right", fontsize=8)
ax.set_yticks(range(len(sig)))
ax.set_yticklabels(sig.index, fontsize=6.5)
ax.set_title("RM2Target v2.0 evidence for the 47 signature genes\n"
             "(Homo sapiens, m6A; 19 WERs with CLIP-tier records; "
             "evidence tier per WER)", fontsize=10.5)
ax.set_xticks(np.arange(-.5, len(wers)), minor=True)
ax.set_yticks(np.arange(-.5, len(sig)), minor=True)
ax.grid(which="minor", color="white", linewidth=0.4)
ax.legend(handles=[Patch(fc="#cb181d", label="Validated (literature)"),
                   Patch(fc="#4292c6", label="Perturbation-seq"),
                   Patch(fc="#9ecae1", label="Binding (CLIP/RIP/ChIP)"),
                   Patch(fc="#f2f2f2", label="No record")],
          loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8, frameon=False)
plt.tight_layout()
plt.savefig(f"{FIG}/figS_rm2target_evidence_heatmap.png", dpi=180)
print("Figure S1 saved")
