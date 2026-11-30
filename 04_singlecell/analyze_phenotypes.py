# -*- coding: utf-8 -*-
"""
将 47 基因签名映射到 Pu et al. 的三种甲状腺细胞表型：
follicular-like / p-EMT-like / dediff-like（标记基因取自原文 Fig.4 及补充）。
输入：data/gse184362_processed.h5ad + data/gse184362_scores.csv
"""
import os
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats

BASE = r'D:\投稿\双热点基因\双热点基因\pilot分析'
FIG = os.path.join(BASE, 'figures')

# Pu et al. Nat Commun 2021 表型标记
PHENO = {
    'follicular-like': ['TG', 'TPO', 'TFF3', 'DIO2', 'ID4', 'IYD', 'SOX9', 'PKHD1L1'],
    'p-EMT-like':      ['SDC4', 'ECM1', 'LGALS1', 'HMGA2', 'EGR1', 'CLDN3', 'CLDN4', 'VIM'],
    'dediff-like':     ['GATA2', 'MYC', 'SOX4', 'TMSB4X', 'S100A4', 'FN1', 'HSPB1', 'FOS', 'IER2'],
}

adata = ad.read_h5ad(os.path.join(BASE, 'data', 'gse184362_processed.h5ad'))
print(adata.shape, 'sig_score 缺失:', adata.obs.sig_score.isna().sum(), flush=True)

def zmean(a, genes):
    use = [g for g in genes if g in a.raw.var_names]
    X = a.raw[:, use].X
    if sp.issparse(X): X = X.toarray()
    X = np.asarray(X, dtype=np.float32)
    mu, sd = X.mean(0), X.std(0); sd[sd == 0] = 1
    return ((X - mu) / sd).mean(1)

for ph, gs in PHENO.items():
    adata.obs['ph_' + ph] = zmean(adata, gs)
    print(ph, '命中基因 %d/%d' % (len([g for g in gs if g in adata.raw.var_names]), len(gs)), flush=True)

thy = adata.obs[adata.obs.celltype == 'Thyrocyte'].copy()
ph_cols = ['ph_follicular-like', 'ph_p-EMT-like', 'ph_dediff-like']
thy['phenotype'] = thy[ph_cols].idxmax(axis=1).str.replace('ph_', '')

#  sanity：表型 vs TDS（应 follicular 最高、dediff 最低）
print('\n表型 × TDS/sig 中位数:')
tab = thy.groupby('phenotype')[['TDS', 'sig_score', 'ph_dediff-like']].median()
print(tab, flush=True)

print('\n各组织表型构成(%):')
comp = thy.groupby(['tissue', 'phenotype']).size().unstack(fill_value=0)
comp_pct = (comp.T / comp.sum(axis=1)).T * 100
print(comp_pct.round(1), flush=True)

# 统计检验：dediff vs 其他 sig_score
ded = thy[thy.phenotype == 'dediff-like'].sig_score
oth = thy[thy.phenotype != 'dediff-like'].sig_score
u, p = stats.mannwhitneyu(ded, oth)
rho, pr = stats.spearmanr(thy.sig_score, thy['ph_dediff-like'])
print('\ndediff-like vs 其他 sig_score: U test P=%.2e' % p, flush=True)
print('sig_score vs dediff 分数: rho=%.3f P=%.2e' % (rho, pr), flush=True)
rho2, pr2 = stats.spearmanr(thy.sig_score, thy['ph_follicular-like'])
print('sig_score vs follicular 分数: rho=%.3f P=%.2e' % (rho2, pr2), flush=True)

thy.to_csv(os.path.join(BASE, 'data', 'gse184362_thyrocyte_phenotypes.csv'))
comp_pct.to_csv(os.path.join(BASE, 'data', 'gse184362_phenotype_composition.csv'))

# ---------- 图 ----------
fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))

# 1. 各组织表型构成堆积图
order = ['P', 'T', 'LN', 'SC']
order = [o for o in order if o in comp_pct.index]
colors = {'follicular-like': '#4daf4a', 'p-EMT-like': '#ff7f00', 'dediff-like': '#e41a1c'}
bottom = np.zeros(len(order))
for ph in ['follicular-like', 'p-EMT-like', 'dediff-like']:
    v = comp_pct.loc[order, ph].values
    axes[0].bar(order, v, bottom=bottom, color=colors[ph], label=ph)
    bottom += v
axes[0].set_ylabel('% of thyrocytes'); axes[0].set_title('Phenotype composition by tissue')
axes[0].legend(fontsize=8)

# 2. 三表型 sig_score 箱线
ph_order = ['follicular-like', 'p-EMT-like', 'dediff-like']
data = [thy[thy.phenotype == ph].sig_score for ph in ph_order]
bp = axes[1].boxplot(data, showfliers=False, widths=0.5, patch_artist=True)
for patch, ph in zip(bp['boxes'], ph_order):
    patch.set_facecolor(colors[ph]); patch.set_alpha(0.7)
axes[1].set_xticks([1, 2, 3], ph_order, rotation=15)
axes[1].set_title('Stress x m6A signature by phenotype')

# 3. sig vs dediff 分数散点
axes[2].scatter(thy['ph_dediff-like'], thy.sig_score, s=1, alpha=0.1, c='grey')
axes[2].set_xlabel('dediff-like score'); axes[2].set_ylabel('sig_score')
axes[2].set_title('rho=%.2f, P=%.1e' % (rho, pr))
plt.tight_layout()
plt.savefig(os.path.join(FIG, 'fig13_phenotype_mapping.png'), dpi=150)
plt.close()
print('DONE', flush=True)