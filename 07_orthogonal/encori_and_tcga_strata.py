"""Orthogonal evidence for the differentiation axis.

1) ENCORI/starBase RBPTarget API (hg38, >=1 CLIP experiment): which m6A readers
   bind the SLC5A5, PAX8 and TG transcripts.
2) TCGA-THCA stratification: SLC5A5 expression in IGF2BP2-high vs -low tumors,
   and Spearman correlations of key regulators with differentiation genes.

Outputs: encori_<GENE>.txt raw tables; printed summary statistics.
"""
import sys, gzip
import pandas as pd
import requests
from scipy.stats import spearmanr, mannwhitneyu

TCGA = sys.argv[1] if len(sys.argv) > 1 else "../data"
OUT = sys.argv[2] if len(sys.argv) > 2 else "."

READERS = ("IGF2BP", "YTHDF", "YTHDC", "HNRNP", "ELAVL1", "FMR1", "RBMX", "LRPPRC")

# ---- 1. ENCORI CLIP evidence ----
for g in ["SLC5A5", "PAX8", "TG"]:
    url = ("https://rnasysu.com/encori/api/RBPTarget/?assembly=hg38"
           f"&geneType=mRNA&RBP=all&clipExpNum=1&pancancerNum=0&target={g}&cellType=all")
    txt = requests.get(url, timeout=60).text
    with open(f"{OUT}/encori_{g}.txt", "w") as f:
        f.write(txt)
    hits = [l.split("\t") for l in txt.splitlines()
            if not l.startswith(("#", "RBP", "<")) and "\t" in l]
    m6a = sorted({h[0] for h in hits if h[0].startswith(READERS)})
    print(f"{g}: m6A-reader CLIP binders -> {', '.join(m6a)}")

# ---- 2. TCGA stratification ----
with gzip.open(f"{TCGA}/THCA_HiSeqV2.gz", "rt") as f:
    expr = pd.read_csv(f, sep="\t", index_col=0)
expr.index = expr.index.astype(str).str.split("|").str[0]
expr = expr[~expr.index.duplicated(keep="first")]

x = expr.loc["IGF2BP2"]
med = x.median()
hi, lo = expr.loc["SLC5A5"][x >= med], expr.loc["SLC5A5"][x < med]
u, p = mannwhitneyu(hi, lo)
print(f"IGF2BP2-high vs low: SLC5A5 median {hi.median():.2f} vs {lo.median():.2f} "
      f"(log2), fold={2 ** (hi.median() - lo.median()):.2f}, P={p:.2e}")

TDS16 = ["DIO1", "DIO2", "DUOX1", "DUOX2", "FOXE1", "GLIS3", "NKX2-1", "PAX8",
         "SLC26A4", "SLC5A5", "SLC5A8", "TG", "THRB", "TPO", "TSHR", "TFF3"]
tds = expr.loc[[g for g in TDS16 if g in expr.index]].mean(axis=0)
for rbp in ["IGF2BP1", "IGF2BP2", "IGF2BP3"]:
    r, p = spearmanr(expr.loc[rbp], tds)
    print(f"{rbp} vs TDS: rho={r:+.3f}, P={p:.2e}")
