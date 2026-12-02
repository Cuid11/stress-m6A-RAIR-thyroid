# -*- coding: utf-8 -*-
"""TDS-itself reference AUCs for Table S4 (head-to-head control).
Same conventions as the signature rows: roc_auc_score(y_endpoint, -score).
Reproduces the published signature AUCs (GSE151179 0.693; GSE33630 0.977)
as a convention check before computing the TDS-only reference values.
Output: ../data/tds_reference_auc.txt
  GSE151179 RAIR-vs-avid:  TDS AUC=0.629 (signature 47-gene 0.693)
  GSE33630  ATC-vs-rest:   TDS AUC=0.995 (signature 47-gene 0.977)
"""
import os, re, json
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
FIG = os.path.join(BASE, "figures")

TDS16 = ["DIO1","DIO2","DUOX1","DUOX2","FOXE1","GLIS3","NKX2-1","PAX8",
         "SLC26A4","SLC5A5","SLC5A8","TG","THRB","TPO","TSHR","TFF3"]

# ---------------- GSE151179 (per-sample GSM files) ----------------
probe2sym = json.load(open(os.path.join(DATA, "probe2symbol.json")))
probes = set(probe2sym)

expr, meta_all = {}, {}
for fn in sorted(os.listdir(os.path.join(DATA, "gsm_full"))):
    txt = open(os.path.join(DATA, "gsm_full", fn), encoding="utf-8", errors="ignore").read()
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
    expr[acc] = d

mdf = pd.DataFrame(meta_all).T
X = pd.DataFrame(expr)
Z = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1).replace(0, np.nan), axis=0)
tissue = mdf["source"].str.lower().str.contains("non-neoplastic")
resp = mdf["patient rai responce"].str.lower()
grp = pd.Series(np.where(tissue, "normal",
                         np.where(resp.str.contains("refractory"), "RAIR", "avid")),
                index=mdf.index)

TDS = Z.loc[[g for g in TDS16 if g in Z.index]].mean(axis=0)
coef = pd.read_csv(os.path.join(FIG, "signature_lasso_TDS.csv"), index_col=0).iloc[:, 0]
sig_avail = [g for g in coef.index if g in Z.index]
sig = (Z.loc[sig_avail].T * coef[sig_avail]).sum(axis=1)

tu = grp[grp != "normal"].index
y_rair = (grp[tu] == "RAIR").astype(int)
auc_sig = roc_auc_score(y_rair, -sig[tu])
auc_tds = roc_auc_score(y_rair, -TDS[tu])
print(f"GSE151179 (n={len(tu)} tumors): signature AUC={auc_sig:.3f} | TDS AUC={auc_tds:.3f}")

# ---------------- GSE33630 (cached per-sample scores) ----------------
o = pd.read_csv(os.path.join(FIG, "gse33630_scores.csv"), index_col=0)
y_atc = (o.group == "ATC").astype(int)
auc_sig2 = roc_auc_score(y_atc, -o.sig_score)
auc_tds2 = roc_auc_score(y_atc, -o.TDS)
print(f"GSE33630 (n={len(o)}): signature AUC={auc_sig2:.3f} | TDS AUC={auc_tds2:.3f}")

with open(os.path.join(DATA, "tds_reference_auc.txt"), "w") as f:
    f.write(f"GSE151179 RAIR-vs-avid TDS AUC={auc_tds:.3f} (signature 47-gene AUC={auc_sig:.3f})\n")
    f.write(f"GSE33630 ATC-vs-rest TDS AUC={auc_tds2:.3f} (signature 47-gene AUC={auc_sig2:.3f})\n")
print("saved tds_reference_auc.txt")
