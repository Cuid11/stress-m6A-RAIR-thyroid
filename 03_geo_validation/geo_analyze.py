# -*- coding: utf-8 -*-
"""GSE151179 analysis from per-sample full records (gsm_full/*.txt)."""
import os, json, re
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = r"D:\投稿\双热点基因\双热点基因\pilot分析\data"
FIG = r"D:\投稿\双热点基因\双热点基因\pilot分析\figures"
os.makedirs(FIG, exist_ok=True)

probe2sym = json.load(open(f"{DATA}/probe2symbol.json"))
probes = set(probe2sym)

TDS16 = ["DIO1","DIO2","DUOX1","DUOX2","FOXE1","GLIS3","NKX2-1","PAX8",
         "SLC26A4","SLC5A5","SLC5A8","TG","THRB","TPO","TSHR","TFF3"]
M6A = {"writers": ["METTL3","METTL14","KIAA1429","RBM15","RBM15B","ZC3H13","CBLL1","PCIF1"],
       "erasers": ["FTO","ALKBH5"],
       "readers": ["YTHDF1","YTHDF2","YTHDF3","YTHDC1","YTHDC2","IGF2BP1","IGF2BP2","IGF2BP3",
                   "HNRNPA2B1","HNRNPC","LRPPRC","FMR1","ELAVL1"]}
ALL = sum(M6A.values(), [])

records = {}
expr = {}
for fn in sorted(os.listdir(f"{DATA}/gsm_full")):
    txt = open(f"{DATA}/gsm_full/{fn}", encoding="utf-8", errors="ignore").read()
    acc = fn.replace(".txt", "")
    meta = {}
    for m in re.finditer(r"^!Sample_characteristics_ch1 = (.+)$", txt, re.M):
        line = m.group(1)
        if ": " in line:
            k, v = line.split(": ", 1)
            meta[k.strip().lower()] = v.strip()
    tm = re.search(r"^!Sample_source_name_ch1 = (.+)$", txt, re.M)
    meta["source"] = tm.group(1).strip() if tm else ""
    records[acc] = meta
    # table
    part = txt.split("!sample_table_begin")[1].split("!sample_table_end")[0]
    d = {}
    for line in part.splitlines()[1:]:
        p, _, v = line.partition("\t")
        if p in probes:
            try: d[probe2sym[p]] = float(v)
            except ValueError: pass
    expr[acc] = d

mdf = pd.DataFrame(records).T
print(mdf[["source","tissue type","patient rai responce","collection before/after rai","rai uptake at the metastatic site"]].to_string())
X = pd.DataFrame(expr)
print("\nexpr matrix:", X.shape, "| genes found:", X.shape[0])
print("genes present:", sorted(X.index.tolist()))

tissue = mdf["source"].str.lower().str.contains("non-neoplastic")
resp = mdf["patient rai responce"].str.lower()
grp = pd.Series(np.where(tissue, "normal", np.where(resp.str.contains("refractory"), "RAIR", "avid")), index=mdf.index)
print("\ngroup counts:\n", grp.value_counts().to_string())

Z = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1).replace(0, np.nan), axis=0)
tds_ok = [g for g in TDS16 if g in Z.index]
TDS = Z.loc[tds_ok].mean(axis=0)
print("TDS from", len(tds_ok), "genes")

tu = grp[grp != "normal"].index
rows = []
for g in X.index:
    v = X.loc[g]
    r, p = stats.spearmanr(v[tu], TDS[tu])
    rair = v[(grp == "RAIR")]; avid = v[(grp == "avid")]
    p_grp = stats.mannwhitneyu(rair, avid)[1] if len(rair) and len(avid) else np.nan
    rows.append({"gene": g, "rho_TDS": r, "p_TDS": p,
                 "median_RAIP": float(rair.median()), "median_avid": float(avid.median()),
                 "p_RAIP_vs_avid": p_grp})
res = pd.DataFrame(rows).set_index("gene").sort_values("rho_TDS")
res.to_csv(f"{FIG}/geo_gse151179_results.csv")
print("\n", res.round(3).to_string())

print("\nTDS by group:")
for g in ["normal", "avid", "RAIR"]:
    m = grp == g
    print(f"  {g}: n={m.sum()}, median={TDS[m].median():.2f}")
rair_t = grp == "RAIR"; avid_t = grp == "avid"
print("TDS RAIR vs avid P =", stats.mannwhitneyu(TDS[rair_t], TDS[avid_t])[1])

genes_show = [g for g in ["METTL3","FTO","ALKBH5","IGF2BP2","IGF2BP3","SLC5A5"] if g in X.index]
n = len(genes_show) + 1
fig, axes = plt.subplots(1, n, figsize=(3.0*n, 4))
for ax, g in zip(axes, genes_show + ["__TDS__"]):
    v = TDS if g == "__TDS__" else X.loc[g]
    d0 = v[grp == "normal"]; d1 = v[grp == "avid"]; d2 = v[grp == "RAIR"]
    bp = ax.boxplot([d0, d1, d2], tick_labels=["Normal", "Avid", "RAIR"], patch_artist=True)
    for patch, c in zip(bp["boxes"], ["#999999", "#2e86ab", "#d1495b"]):
        patch.set_facecolor(c); patch.set_alpha(0.6)
    p = stats.mannwhitneyu(d1, d2)[1] if len(d1) and len(d2) else np.nan
    ax.set_title(f"{g if g != '__TDS__' else 'TDS'}\nRAIR vs avid P={p:.2g}", fontsize=9)
    ax.tick_params(axis="x", labelsize=8)
plt.suptitle("GSE151179: normal vs RAI-avid vs RAI-refractory PTC")
plt.tight_layout(); plt.savefig(f"{FIG}/fig5_GSE151179_groups.png", dpi=160); plt.close()

fig, axes = plt.subplots(1, 4, figsize=(15, 4))
for ax, g in zip(axes, ["METTL3","FTO","ALKBH5","IGF2BP2"]):
    if g not in X.index: continue
    v = X.loc[g][tu]; t = TDS[tu]
    cols = grp[tu].map({"avid": "#2e86ab", "RAIR": "#d1495b"})
    ax.scatter(v, t, s=22, c=cols, alpha=0.75, edgecolor="none")
    m_, b_ = np.polyfit(v, t, 1)
    xs = np.linspace(v.min(), v.max(), 30)
    ax.plot(xs, m_*xs+b_, color="black", lw=1)
    r, p = stats.spearmanr(v, t)
    ax.set_xlabel(g); ax.set_ylabel("TDS")
    ax.set_title(f"{g} vs TDS (GSE151179)\nrho={r:.2f}, P={p:.1e}", fontsize=9)
plt.tight_layout(); plt.savefig(f"{FIG}/fig7_GSE151179_scatters.png", dpi=160); plt.close()
print("\nDONE")