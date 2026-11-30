# -*- coding: utf-8 -*-
"""精简版签名敏感性分析：LASSO 路径取 ~15-20 基因，三层验证对比全量版。"""
import os, re, json, gzip
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DATA = r"D:\投稿\双热点基因\双热点基因\pilot分析\data"
FIG = r"D:\投稿\双热点基因\双热点基因\pilot分析\figures"
TDS16 = ["DIO1","DIO2","DUOX1","DUOX2","FOXE1","GLIS3","NKX2-1","PAX8",
         "SLC26A4","SLC5A5","SLC5A8","TG","THRB","TPO","TSHR","TFF3"]

# ---------- 1. TCGA 数据与 LASSO 路径 ----------
with gzip.open(f"{DATA}/THCA_HiSeqV2.gz", "rt") as f:
    expr = pd.read_csv(f, sep="\t", index_col=0)
expr.index = expr.index.astype(str).str.split("|").str[0]
expr = expr[~expr.index.duplicated(keep="first")]
tumor = [c for c in expr.columns if len(c) >= 15 and c[13:15] == "01"]
X = expr[tumor]
zX = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1), axis=0)
TDS = zX.loc[[g for g in TDS16 if g in zX.index]].mean(axis=0)

cand = pd.read_csv(f"{FIG}/candidates_SRG_x_m6A.csv", index_col=0)
cg = cand.index.tolist()
Xs = zX.loc[cg].T.values
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import lasso_path
Xs = StandardScaler().fit_transform(Xs)
ys = TDS.values
alphas, coefs, _ = lasso_path(Xs, ys, n_alphas=200)
nz = (coefs != 0).sum(axis=0)
# 选最接近 18 个非零的解
i18 = np.argmin(np.abs(nz - 18))
coef18 = pd.Series(coefs[:, i18], index=cg)
sel = coef18[coef18 != 0].sort_values()
print('精简签名 %d 个基因 (alpha=%.4f):' % (len(sel), alphas[i18]))
print(sel.round(4).to_string())
sel.to_csv(f"{FIG}/signature_reduced.csv")

full = pd.read_csv(f"{FIG}/signature_lasso_TDS.csv", index_col=0).iloc[:, 0]

def sig_score(zmat, coef_s):
    av = [g for g in coef_s.index if g in zmat.index]
    return (zmat.loc[av].T * coef_s[av]).sum(axis=1), len(av)

sig_r, _ = sig_score(zX, sel)
sig_f, _ = sig_score(zX, full)
r_r, _ = stats.spearmanr(sig_r, TDS)
r_f, _ = stats.spearmanr(sig_f, TDS)
print('\nTCGA: 精简 rho=%.3f | 全量 rho=%.3f' % (r_r, r_f))

# ---------- 2. GEO 验证（复用解析逻辑） ----------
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
grp = pd.Series(np.where(tissue, "normal", np.where(resp.str.contains("refractory"), "RAIR", "avid")), index=mdf.index)
Zg = Xg.sub(Xg.mean(axis=1), axis=0).div(Xg.std(axis=1).replace(0, np.nan), axis=0)
TDSg = Zg.loc[[g for g in TDS16 if g in Zg.index]].mean(axis=0)
tu = grp[grp != "normal"].index

sigr_g, n_r = sig_score(Zg, sel)
sigf_g, n_f = sig_score(Zg, full)
rr_g, pr_g = stats.spearmanr(sigr_g[tu], TDSg[tu])
rf_g, pf_g = stats.spearmanr(sigf_g[tu], TDSg[tu])
print('GEO:  精简 rho=%.3f P=%.1e (基因 %d/%d) | 全量 rho=%.3f P=%.1e' % (rr_g, pr_g, n_r, len(sel), rf_g, pf_g))
for s, nm in [(sigr_g, '精简'), (sigf_g, '全量')]:
    print('  %s 组间: normal %.2f > avid %.2f > RAIR %.2f' % (
        nm, s[grp=="normal"].median(), s[grp=="avid"].median(), s[grp=="RAIR"].median()))

# ---------- 3. 单细胞验证 ----------
import anndata as ad
import scipy.sparse as sp
adata = ad.read_h5ad(f"{DATA}/gse184362_processed.h5ad")
def zmat(a, genes):
    X = a.raw[:, genes].X
    if sp.issparse(X): X = X.toarray()
    X = np.asarray(X, dtype=np.float32)
    mu, sd = X.mean(0), X.std(0); sd[sd == 0] = 1
    return (X - mu) / sd
av_r = [g for g in sel.index if g in adata.raw.var_names]
av_f = [g for g in full.index if g in adata.raw.var_names]
sc_r = (zmat(adata, av_r) * sel[av_r].values.astype(np.float32)).sum(1)
sc_f = adata.obs.sig_score.values
thy = adata.obs[adata.obs.celltype == 'Thyrocyte'].copy()
thy['sig_red'] = sc_r[adata.obs.celltype == 'Thyrocyte']
rho_r, p_r = stats.spearmanr(thy.sig_red, thy.TDS)
rho_f, p_f = stats.spearmanr(thy.sig_score, thy.TDS)
print('单细胞甲状腺细胞: 精简 rho=%.3f (%d/%d 基因) | 全量 rho=%.3f' % (rho_r, len(av_r), len(sel), rho_f))
print('  精简版组织梯度:', thy.groupby('tissue').sig_red.median().round(3).to_dict())

# ---------- 4. 对比图 ----------
fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
layers = ['TCGA\n(train)', 'GSE151179\n(external)', 'Single-cell\n(thyrocytes)']
x = np.arange(3)
axes[0].bar(x - 0.18, [r_f, rf_g, rho_f], 0.35, label='Full (47)', color='#888')
axes[0].bar(x + 0.18, [r_r, rr_g, rho_r], 0.35, label='Reduced (%d)' % len(sel), color='#2e86ab')
axes[0].set_xticks(x, layers); axes[0].set_ylabel('Spearman rho with TDS'); axes[0].legend()
axes[0].set_title('Full vs reduced signature')
cols = grp[tu].map({"avid": "#2e86ab", "RAIR": "#d1495b"})
axes[1].scatter(sigr_g[tu], TDSg[tu], s=28, c=cols, alpha=0.8, edgecolor="none")
m_, b_ = np.polyfit(sigr_g[tu], TDSg[tu], 1)
xs = np.linspace(sigr_g[tu].min(), sigr_g[tu].max(), 30)
axes[1].plot(xs, m_*xs+b_, c='k', lw=1)
axes[1].set_xlabel('Reduced signature'); axes[1].set_ylabel('TDS')
axes[1].set_title('GEO validation (reduced)\nrho=%.2f, P=%.1e' % (rr_g, pr_g))
axes[2].scatter(thy.sig_red, thy.TDS, s=1, alpha=0.1, c='grey')
axes[2].set_xlabel('Reduced signature'); axes[2].set_ylabel('TDS')
axes[2].set_title('Single-cell (reduced)\nrho=%.2f' % rho_r)
plt.tight_layout(); plt.savefig(f"{FIG}/fig15_reduced_signature.png", dpi=150); plt.close()
print('DONE')