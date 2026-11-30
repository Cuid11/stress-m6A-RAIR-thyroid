# -*- coding: utf-8 -*-
"""GSE151179 pilot validation: m6A machinery vs differentiation / RAI-refractory status."""
import gzip, io, json, os, sys
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = r"D:\投稿\双热点基因\双热点基因\pilot分析\data"
FIG = r"D:\投稿\双热点基因\双热点基因\pilot分析\figures"
os.makedirs(FIG, exist_ok=True)

TDS16 = ["DIO1","DIO2","DUOX1","DUOX2","FOXE1","GLIS3","NKX2-1","PAX8",
         "SLC26A4","SLC5A5","SLC5A8","TG","THRB","TPO","TSHR","TFF3"]
M6A = {"writers": ["METTL3","METTL14","WTAP","KIAA1429","RBM15","RBM15B","ZC3H13","CBLL1","PCIF1","METTL16"],
       "erasers": ["FTO","ALKBH5"],
       "readers": ["YTHDF1","YTHDF2","YTHDF3","YTHDC1","YTHDC2","IGF2BP1","IGF2BP2","IGF2BP3",
                   "HNRNPA2B1","HNRNPC","HNRNPG","RBMX","LRPPRC","FMR1","ELAVL1"]}
ALL = sum(M6A.values(), [])

# ---------- 1. parse series matrix ----------
raw = open(f"{DATA}/GSE151179_series_matrix.txt", encoding="utf-8", errors="ignore").read()
meta_lines = [l for l in raw.splitlines() if l.startswith("!")]
tbl = raw.split("!series_matrix_table_begin")[1].split("!series_matrix_table_end")[0]
mat = pd.read_csv(io.StringIO(tbl), sep="\t", index_col=0)
print("matrix:", mat.shape, "| first IDs:", list(mat.index[:3]))

# sample metadata
def get_meta(tag):
    for l in meta_lines:
        if l.startswith(tag):
            return [v.strip('"') for v in l.split("\t")[1:]]
    return []
titles = get_meta("!Sample_title")
chars = get_meta("!Sample_characteristics_ch1")
sources = get_meta("!Sample_source_name_ch1")
gsms = get_meta("!Sample_geo_accession")
print("\n-- sample table --")
for i in range(min(10, len(titles))):
    print(gsms[i], "|", titles[i][:40], "|", sources[i][:40], "|", chars[i][:80])
print("... total", len(titles))

# ---------- 2. ID -> symbol ----------
# try: already symbols?
ids = mat.index.astype(str)
sym_map = {}
if any(i in ("METTL3","FTO") for i in ids):
    print("IDs are gene symbols")
    sym_map = {i: i for i in ids}
elif os.path.exists(f"{DATA}/probe2symbol.json"):
    sym_map = json.load(open(f"{DATA}/probe2symbol.json"))
    print("loaded probe2symbol.json")
else:
    print("need probe mapping -> run geo_map_probes.py first")
    sys.exit(1)

mat["sym"] = [sym_map.get(str(i)) for i in mat.index]
mat = mat.dropna(subset=["sym"])
mat = mat.groupby("sym").max()  # collapse: highest-expressing probe per gene
print("gene-level matrix:", mat.shape)
found = [g for g in TDS16 + ALL if g in mat.index]
print("TDS genes found:", sum(1 for g in TDS16 if g in mat.index), "/16; m6A found:",
      sum(1 for g in ALL if g in mat.index), "/", len(ALL))

# ---------- 3. grouping ----------
group = pd.Series(index=mat.columns, dtype=object)
tissue = pd.Series(index=mat.columns, dtype=object)
for i, c in enumerate(mat.columns):
    t = (titles[i] + " " + chars[i] + " " + sources[i]).lower() if i < len(titles) else ""
    if any(k in t for k in ["refractory", "rair", "resistant"]):
        group[c] = "RAI-refractory"
    elif any(k in t for k in ["avid", "sensitive"]):
        group[c] = "RAI-avid"
    tissue[c] = "normal" if any(k in t for k in ["non-neoplastic", "normal", "peritumoral", "adjacent"]) else "tumor"
print("\ngroup counts:"); print(group.value_counts(dropna=False).to_string())
print("tissue counts:"); print(tissue.value_counts(dropna=False).to_string())

# ---------- 4. scores & stats ----------
Z = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1).replace(0, np.nan), axis=0)
tds_genes = [g for g in TDS16 if g in Z.index]
TDS = Z.loc[tds_genes].mean(axis=0)

def wtest(a, b):
    s, p = stats.mannwhitneyu(a, b)
    return p

rows = []
for g in ALL + ["SLC5A5","PAX8"]:
    if g not in mat.index: continue
    v = mat.loc[g]
    r, p = stats.spearmanr(v, TDS)
    rec = {"gene": g, "rho_TDS": round(r, 3), "p_TDS": p}
    for grp_name in ["RAI-refractory", "RAI-avid"]:
        m = (group == grp_name) & (tissue == "tumor")
        rec[f"median_{grp_name}"] = round(float(v[m].median()), 3) if m.any() else np.nan
    m1 = (group == "RAI-refractory") & (tissue == "tumor")
    m2 = (group == "RAI-avid") & (tissue == "tumor")
    if m1.any() and m2.any():
        rec["p_RAIR_vs_avid"] = wtest(v[m1], v[m2])
    rows.append(rec)
res = pd.DataFrame(rows).set_index("gene")
res.to_csv(f"{FIG}/geo_gse151179_results.csv")
print("\n", res.round(4).to_string())

# TDS by group
print("\nTDS by group (tumors):")
for grp in ["RAI-refractory", "RAI-avid"]:
    m = (group == grp) & (tissue == "tumor")
    if m.any(): print(f"  {grp}: n={m.sum()}, median={TDS[m].median():.2f}")
m1 = (group == "RAI-refractory") & (tissue == "tumor")
m2 = (group == "RAI-avid") & (tissue == "tumor")
if m1.any() and m2.any():
    print("  TDS RAIR vs avid P =", wtest(TDS[m1], TDS[m2]))

# ---------- 5. figures ----------
genes_show = [g for g in ["METTL3","FTO","ALKBH5","IGF2BP2","SLC5A5"] if g in mat.index]
n = len(genes_show) + 1
fig, axes = plt.subplots(1, n, figsize=(3.2 * n, 4))
for ax, g in zip(axes, list(genes_show) + ["__TDS__"]):
    v = TDS if g == "__TDS__" else mat.loc[g]
    d1 = v[(group == "RAI-refractory") & (tissue == "tumor")].dropna()
    d2 = v[(group == "RAI-avid") & (tissue == "tumor")].dropna()
    bp = ax.boxplot([d1, d2], tick_labels=["RAIR", "avid"], patch_artist=True)
    for patch, c in zip(bp["boxes"], ["#d1495b", "#2e86ab"]):
        patch.set_facecolor(c); patch.set_alpha(0.6)
    p = wtest(d1, d2) if len(d1) and len(d2) else np.nan
    ax.set_title(f"{g if g != '__TDS__' else 'TDS'}\nP={p:.1e}" if p == p else g, fontsize=9)
plt.suptitle("GSE151179: RAI-refractory vs RAI-avid PTC")
plt.tight_layout(); plt.savefig(f"{FIG}/fig5_GSE151179_groups.png", dpi=160); plt.close()
print("\nDONE")