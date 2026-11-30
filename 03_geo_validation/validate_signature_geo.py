# -*- coding: utf-8 -*-
"""Validate LASSO signature in GSE151179 (extend probe map to signature genes)."""
import os, re, json, sqlite3, time, urllib.request
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = r"D:\投稿\双热点基因\双热点基因\pilot分析\data"
FIG = r"D:\投稿\双热点基因\双热点基因\pilot分析\figures"

TDS16 = ["DIO1","DIO2","DUOX1","DUOX2","FOXE1","GLIS3","NKX2-1","PAX8",
         "SLC26A4","SLC5A5","SLC5A8","TG","THRB","TPO","TSHR","TFF3"]
coef = pd.read_csv(f"{FIG}/signature_lasso_TDS.csv", index_col=0).iloc[:, 0]
sig_genes = coef.index.tolist()
need = [g for g in sig_genes + TDS16]

# extend probe mapping
probe2sym = json.load(open(f"{DATA}/probe2symbol.json"))
have = set(probe2sym.values())
missing = [g for g in need if g not in have]
print("missing genes:", missing)
if missing:
    def post(url, body, tries=6):
        for i in range(tries):
            try:
                req = urllib.request.Request(url, data=body.encode(),
                    headers={"Content-Type":"application/x-www-form-urlencoded","User-Agent":"Mozilla/5.0"})
                return json.load(urllib.request.urlopen(req, timeout=60))
            except Exception as e:
                print("retry", i, repr(e)[:60]); time.sleep(3)
        raise RuntimeError("fail")
    d = post("https://mygene.info/v3/query",
             "q=" + ",".join(missing) + "&scopes=symbol&fields=entrezgene,symbol&species=human&size=100")
    sym2eg = {r["query"]: str(r["entrezgene"]) for r in d if "entrezgene" in r and "notfound" not in r}
    con = sqlite3.connect(f"{DATA}/clariomshumantranscriptcluster.db/inst/extdata/clariomshumantranscriptcluster.sqlite")
    cur = con.cursor()
    eg2probe = {}
    for sym, eg in sym2eg.items():
        rows = cur.execute("SELECT probe_id FROM probes WHERE gene_id=?", (eg,)).fetchall()
        if rows:
            eg2probe[sym] = rows[0][0]
    for sym, p in eg2probe.items():
        probe2sym[p] = sym
    json.dump(probe2sym, open(f"{DATA}/probe2symbol.json", "w"))
    print("added:", eg2probe)
    still = [g for g in need if g not in set(probe2sym.values())]
    print("still missing:", still)

probes = set(probe2sym)

# parse GSM files
expr = {}
meta_all = {}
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
print("expr:", X.shape)
print("signature genes present:", sum(1 for g in sig_genes if g in X.index), "/", len(sig_genes))

tissue = mdf["source"].str.lower().str.contains("non-neoplastic")
resp = mdf["patient rai responce"].str.lower()
grp = pd.Series(np.where(tissue, "normal", np.where(resp.str.contains("refractory"), "RAIR", "avid")), index=mdf.index)

Z = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1).replace(0, np.nan), axis=0)
TDS = Z.loc[[g for g in TDS16 if g in Z.index]].mean(axis=0)
sig_avail = [g for g in sig_genes if g in Z.index]
sig = (Z.loc[sig_avail].T * coef[sig_avail]).sum(axis=1)

tu = grp[grp != "normal"].index
r, p = stats.spearmanr(sig[tu], TDS[tu])
print(f"\nGEO validation (tumors n={len(tu)}): signature vs TDS rho={r:.3f}, P={p:.2e}")
print("TDS genes:", len([g for g in TDS16 if g in Z.index]), "| sig genes:", len(sig_avail))

# groups
for g in ["normal","avid","RAIR"]:
    m = grp == g
    print(f"  sig {g}: n={m.sum()}, median={sig[m].median():.3f} | TDS median={TDS[m].median():.2f}")
ra = grp=="RAIR"; av = grp=="avid"
print("sig RAIR vs avid P=", stats.mannwhitneyu(sig[ra], sig[av])[1])

fig, ax = plt.subplots(figsize=(5.4, 4.4))
cols = grp[tu].map({"avid": "#2e86ab", "RAIR": "#d1495b"})
ax.scatter(sig[tu], TDS[tu], s=30, c=cols, alpha=0.8, edgecolor="none")
m_, b_ = np.polyfit(sig[tu], TDS[tu], 1)
xs = np.linspace(sig[tu].min(), sig[tu].max(), 30)
ax.plot(xs, m_*xs+b_, color="black", lw=1)
ax.set_xlabel("m6A-coupled signature score"); ax.set_ylabel("TDS")
ax.set_title(f"GSE151179 external validation (n={len(tu)})\nrho={r:.2f}, P={p:.1e}")
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([],[],marker='o',ls='',color="#d1495b",label="RAIR"),
                   Line2D([],[],marker='o',ls='',color="#2e86ab",label="avid")])
plt.tight_layout(); plt.savefig(f"{FIG}/fig9_signature_GEO_validation.png", dpi=160); plt.close()
print("DONE")
