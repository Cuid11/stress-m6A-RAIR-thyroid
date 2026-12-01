"""Independent validation in GSE33630 via refine.bio (Figure 5).

GSE33630 (Tomas et al., Oncogene 2012; PMID 22266856): 45 non-neoplastic
thyroids, 49 PTCs, 11 anaplastic thyroid carcinomas on Affymetrix HG-U133
Plus 2.0. Data were obtained in processed, quantile-normalized form from
refine.bio (dataset download API); Ensembl IDs were mapped to symbols with
mygene.info. Signature scores use gene-wise z-scores within the cohort
(same convention as the GSE151179 validation).

Outputs: gse33630_scores.csv, fig5_gse33630_validation.png
"""
import sys, json
import pandas as pd
import numpy as np
from scipy.stats import spearmanr, kruskal, mannwhitneyu
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RB = sys.argv[1] if len(sys.argv) > 1 else "refinebio_gse33630"   # unzipped refine.bio dir
SIG = sys.argv[2] if len(sys.argv) > 2 else "signature_lasso_TDS.csv"
OUT = sys.argv[3] if len(sys.argv) > 3 else "."

ex = pd.read_csv(f"{RB}/GSE33630/GSE33630.tsv", sep="\t", index_col=0)
md = json.load(open(f"{RB}/aggregated_metadata.json"))
titles = {g: md["samples"][g]["refinebio_title"] for g in ex.columns}
grp = pd.Series({g: ("ATC" if t.startswith("ATC") else ("N" if t.endswith("N") else "PTC"))
                 for g, t in titles.items()})

# symbol mapping (mygene.info, Ensembl gene IDs)
sig = pd.read_csv(SIG, index_col=0).iloc[:, 0]
sig.index = sig.index.str.upper()
TDS16 = ["DIO1", "DIO2", "DUOX1", "DUOX2", "FOXE1", "GLIS3", "NKX2-1", "PAX8",
         "SLC26A4", "SLC5A5", "SLC5A8", "TG", "THRB", "TPO", "TSHR", "TFF3"]
allg = sorted(set(sig.index) | set(TDS16))
import requests
r = requests.post("https://mygene.info/v3/query",
                  data={"q": ",".join(allg), "scopes": "symbol",
                        "fields": "ensembl.gene,symbol", "species": "human",
                        "size": len(allg) * 2}, timeout=60)
ensg = {}
for rec in r.json():
    q = rec.get("query", "").upper()
    if rec.get("symbol", "").upper() == q and "ensembl" in rec:
        e = rec["ensembl"]
        ensg[q] = e["gene"] if isinstance(e, dict) else e[0]["gene"]

exg = ex.rename(index={e: g for g, e in ensg.items() if e in ex.index})
exg = exg[~exg.index.duplicated(keep="first")]
avail = [g for g in sig.index if g in exg.index]
print(f"signature coverage: {len(avail)}/47; TDS coverage: "
      f"{len([g for g in TDS16 if g in exg.index])}/16")

z = (exg.T - exg.T.mean()) / exg.T.std()
score = z[avail].mul(sig.loc[avail], axis=1).sum(axis=1)
tds = z[[g for g in TDS16 if g in exg.index]].mean(axis=1)

out = pd.DataFrame({"group": grp, "sig_score": score, "TDS": tds}).dropna()
out.to_csv(f"{OUT}/gse33630_scores.csv")

r, p = spearmanr(out.sig_score, out.TDS)
rp, pp = spearmanr(out[out.group == "PTC"].sig_score, out[out.group == "PTC"].TDS)
_, pk_tds = kruskal(*[out[out.group == g].TDS for g in ["N", "PTC", "ATC"]])
_, pk_sig = kruskal(*[out[out.group == g].sig_score for g in ["N", "PTC", "ATC"]])
print(f"ALL n={len(out)}: rho={r:+.3f}, P={p:.2e} | PTC-only rho={rp:+.3f}, P={pp:.2e}")
print(f"TDS gradient P={pk_tds:.2e}; signature gradient P={pk_sig:.2e}")

order = ["N", "PTC", "ATC"]
colors = {"N": "#4c9f70", "PTC": "#e8973d", "ATC": "#b0413e"}
labels = [f"Normal\n(n={(grp == 'N').sum()})", f"PTC\n(n={(grp == 'PTC').sum()})",
          f"ATC\n(n={(grp == 'ATC').sum()})"]
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
for ax, col, ylab, pkx in [(axes[0], "TDS", "Thyroid differentiation score (TDS)", pk_tds),
                           (axes[1], "sig_score", "m6A-coupled signature score", pk_sig)]:
    data = [out[out.group == g][col].values for g in order]
    bp = ax.boxplot(data, tick_labels=labels, patch_artist=True, widths=0.55,
                    medianprops=dict(color="black"))
    for patch, g in zip(bp["boxes"], order):
        patch.set_facecolor(colors[g]); patch.set_alpha(0.75)
    rng = np.random.default_rng(1)
    for i, g in enumerate(order):
        ax.scatter(rng.normal(i + 1, 0.06, len(data[i])), data[i],
                   s=7, color="black", alpha=0.35, zorder=3)
    ax.set_ylabel(ylab)
    ax.set_title(f"{ylab}\nKruskal-Wallis P={pkx:.1e}", fontsize=9)
ax = axes[2]
for g in order:
    s2 = out[out.group == g]
    ax.scatter(s2.sig_score, s2.TDS, s=16, alpha=0.7, color=colors[g], label=g)
ax.set_xlabel("m6A-coupled signature score"); ax.set_ylabel("TDS")
ax.set_title(f"Signature vs TDS (GSE33630)\nrho={r:+.2f}, P={p:.1e}; "
             f"PTC-only rho={rp:+.2f}, P={pp:.1e}", fontsize=9)
ax.legend(frameon=False, fontsize=8)
plt.tight_layout()
plt.savefig(f"{OUT}/fig5_gse33630_validation.png", dpi=180)
print("Figure 5 saved")
