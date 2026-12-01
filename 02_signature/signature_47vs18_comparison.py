# -*- coding: utf-8 -*-
"""A4: head-to-head comparison of the 47-gene vs 18-gene signature across four
layers (TCGA-THCA, GSE151179, GSE33630, single-cell GSE184362), with
discrimination AUCs where a binary endpoint exists.

Outputs:
  figures/table_a4_signature_comparison.csv
  printed summary
"""
import os, re, json, gzip
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

BASE = r"D:\投稿\双热点基因\双热点基因\pilot分析"
DATA = f"{BASE}/data"
FIG = f"{BASE}/figures"
TDS16 = ["DIO1","DIO2","DUOX1","DUOX2","FOXE1","GLIS3","NKX2-1","PAX8",
         "SLC26A4","SLC5A5","SLC5A8","TG","THRB","TPO","TSHR","TFF3"]

full = pd.read_csv(f"{FIG}/signature_lasso_TDS.csv", index_col=0).iloc[:, 0]
red = pd.read_csv(f"{FIG}/signature_reduced.csv", index_col=0).iloc[:, 0]
print(f"full={len(full)} genes, reduced={len(red)} genes", flush=True)

def sig_score(zmat, coef_s):
    av = [g for g in coef_s.index if g in zmat.index]
    return (zmat.loc[av].T * coef_s[av]).sum(axis=1), len(av)

def tds_score(zmat):
    av = [g for g in TDS16 if g in zmat.index]
    return zmat.loc[av].mean(axis=0), len(av)

rows = []

# ---------- 1. TCGA-THCA ----------
with gzip.open(f"{DATA}/THCA_HiSeqV2.gz", "rt") as f:
    expr = pd.read_csv(f, sep="\t", index_col=0)
expr.index = expr.index.astype(str).str.split("|").str[0]
expr = expr[~expr.index.duplicated(keep="first")]
tumor = [c for c in expr.columns if len(c) >= 15 and c[13:15] == "01"]
zX = expr[tumor]
zX = zX.sub(zX.mean(axis=1), axis=0).div(zX.std(axis=1), axis=0)
TDS, ntds = tds_score(zX)
low_tds = (TDS < TDS.quantile(0.25)).astype(int)
for nm, cs in [("47-gene", full), ("18-gene", red)]:
    s, n = sig_score(zX, cs)
    r, p = stats.spearmanr(s, TDS)
    auc = roc_auc_score(low_tds, -s)  # low signature -> low TDS
    rows.append(dict(layer="TCGA-THCA (train, n=505)", signature=nm,
                     genes_used=n, rho=r, p=p, endpoint="TDS<25th pct",
                     auc=auc))
    print(f"TCGA {nm}: rho={r:.3f} (P={p:.1e}), AUC(low TDS)={auc:.3f} [{n} genes]",
          flush=True)

# ---------- 2. GSE151179 ----------
probe2sym = json.load(open(f"{DATA}/probe2symbol.json"))
probes = set(probe2sym)
expr_g, meta_all = {}, {}
for fn in sorted(os.listdir(f"{DATA}/gsm_full")):
    txt = open(f"{DATA}/gsm_full/{fn}", encoding="utf-8", errors="ignore").read()
    acc = fn.replace(".txt", "")
    meta = {}
    for m in re.finditer(r"^!Sample_characteristics_ch1 = (.+)$", txt, re.M):
        if ": " in m.group(1):
            k, v = m.group(1).split(": ", 1)
            meta[k.strip().lower()] = v.strip()
    tm = re.search(r"^!Sample_source_name_ch1 = (.+)$", txt, re.M)
    meta["source"] = tm.group(1).strip() if tm else ""
    meta_all[acc] = meta
    part = txt.split("!sample_table_begin")[1].split("!sample_table_end")[0]
    d = {}
    for line in part.splitlines()[1:]:
        p, _, v = line.partition("\t")
        if p in probes:
            try: d[probe2sym[p]] = float(v)
            except ValueError: pass
    expr_g[acc] = d
mdf = pd.DataFrame(meta_all).T
Xg = pd.DataFrame(expr_g)
tissue = mdf["source"].str.lower().str.contains("non-neoplastic")
resp = mdf["patient rai responce"].str.lower()
grp = pd.Series(np.where(tissue, "normal",
                         np.where(resp.str.contains("refractory"), "RAIR", "avid")),
                index=mdf.index)
Zg = Xg.sub(Xg.mean(axis=1), axis=0).div(Xg.std(axis=1).replace(0, np.nan), axis=0)
TDSg, _ = tds_score(Zg)
tu = grp[grp != "normal"].index
y_rair = (grp[tu] == "RAIR").astype(int)
for nm, cs in [("47-gene", full), ("18-gene", red)]:
    s, n = sig_score(Zg, cs)
    r, p = stats.spearmanr(s[tu], TDSg[tu])
    auc = roc_auc_score(y_rair, -s[tu])
    med = s.groupby(grp).median()
    rows.append(dict(layer=f"GSE151179 (metastatic PTC, n={len(tu)})",
                     signature=nm, genes_used=n, rho=r, p=p,
                     endpoint="RAIR vs avid", auc=auc))
    print(f"GSE151179 {nm}: rho={r:.3f} (P={p:.1e}), AUC(RAIR)={auc:.3f}, "
          f"medians normal={med['normal']:.2f} avid={med['avid']:.2f} "
          f"RAIR={med['RAIR']:.2f} [{n} genes]", flush=True)

# ---------- 3. GSE33630 (refine.bio) ----------
ex = pd.read_csv(r"D:\投稿\双热点基因\双热点基因\data\geo_b1\refinebio_gse33630\GSE33630\GSE33630.tsv",
                 sep="\t", index_col=0)
md = json.load(open(r"D:\投稿\双热点基因\双热点基因\data\geo_b1\refinebio_gse33630\aggregated_metadata.json"))
titles = {g: md["samples"][g]["refinebio_title"] for g in ex.columns}
grp3 = pd.Series({g: ("ATC" if t.startswith("ATC") else ("N" if t.endswith("N") else "PTC"))
                  for g, t in titles.items()})
ensg = json.load(open(r"D:\投稿\双热点基因\双热点基因\_build_rt\ensg_map.json"))
g2e = {g: e for g, e in ensg.items() if e in ex.index}
exg = ex.rename(index={e: g for g, e in g2e.items()})
exg = exg.loc[[g for g in ensg if ensg[g] in set(ex.index)]]
exg = exg[~exg.index.duplicated(keep="first")]
z3 = (exg.T - exg.T.mean()) / exg.T.std()
TDS3 = z3[[g for g in TDS16 if g in z3.columns]].mean(axis=1)
y_atc = (grp3 == "ATC").astype(int)
for nm, cs in [("47-gene", full), ("18-gene", red)]:
    av = [g for g in cs.index if g in z3.columns]
    s = z3[av].mul(cs.loc[av], axis=1).sum(axis=1)
    r, p = stats.spearmanr(s, TDS3)
    ptc = grp3 == "PTC"
    rp, pp = stats.spearmanr(s[ptc], TDS3[ptc])
    auc = roc_auc_score(y_atc, -s)
    rows.append(dict(layer="GSE33630 (normal/PTC/ATC, n=105)", signature=nm,
                     genes_used=len(av), rho=r, p=p, endpoint="ATC vs rest",
                     auc=auc))
    print(f"GSE33630 {nm}: rho={r:.3f} (P={p:.1e}), PTC-only rho={rp:.3f} "
          f"(P={pp:.1e}), AUC(ATC)={auc:.3f} [{len(av)} genes]", flush=True)

# ---------- 4. Single-cell GSE184362 ----------
import anndata as ad
print("loading h5ad (backed)...", flush=True)
a = ad.read_h5ad(f"{DATA}/gse184362_processed.h5ad", backed="r")
genes = sorted(set(full.index) | set(red.index) | set(TDS16))
genes = [g for g in genes if g in a.var_names]
thy_mask = (a.obs["celltype"] == "Thyrocyte").values
sub = a[thy_mask, genes].to_memory()
X = sub.X
if hasattr(X, "toarray"):
    X = X.toarray()
X = np.asarray(X, dtype=np.float64)
mu = X.mean(axis=0); sd = X.std(axis=0); sd[sd == 0] = 1
Z = (X - mu) / sd
gcol = {g: i for i, g in enumerate(genes)}
tds_z = Z[:, [gcol[g] for g in TDS16 if g in gcol]].mean(axis=1)
obs = sub.obs.copy()
for nm, cs in [("47-gene", full), ("18-gene", red)]:
    av = [g for g in cs.index if g in gcol]
    s = (Z[:, [gcol[g] for g in av]] * cs.loc[av].values).sum(axis=1)
    r, p = stats.spearmanr(s, tds_z)
    pb = pd.DataFrame({"sample": obs["sample"].values, "s": s, "tds": tds_z}
                      ).groupby("sample").mean()
    rpb, ppb = stats.spearmanr(pb.s, pb.tds)
    rows.append(dict(layer=f"GSE184362 thyrocytes (cells, n={len(s)})",
                     signature=nm, genes_used=len(av), rho=r, p=p,
                     endpoint="", auc=np.nan))
    rows.append(dict(layer=f"GSE184362 pseudobulk by sample (n={len(pb)})",
                     signature=nm, genes_used=len(av), rho=rpb, p=ppb,
                     endpoint="", auc=np.nan))
    print(f"single-cell {nm}: cell-level rho={r:.3f}, pseudobulk rho={rpb:.3f} "
          f"(P={ppb:.2g}) [{len(av)} genes]", flush=True)

tab = pd.DataFrame(rows)
tab.to_csv(f"{FIG}/table_a4_signature_comparison.csv", index=False)
print("\n", tab.round(4).to_string(index=False))
print("DONE")
