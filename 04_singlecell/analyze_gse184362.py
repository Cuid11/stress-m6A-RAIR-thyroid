# -*- coding: utf-8 -*-
"""
GSE184362 single-cell analysis: m6A-coupled signature + TDS localization
Input: data/GSE184362/*.mtx.gz / barcodes / features (10X format)
Output: figures/fig10-fig13 + data/gse184362_scores.csv
"""
import os, gzip, glob, json
import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp
import scanpy as sc
import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DATA = r'D:\投稿\双热点基因\双热点基因\pilot分析\data\GSE184362'
FIG = r'D:\投稿\双热点基因\双热点基因\pilot分析\figures'
SIG_CSV = r'D:\投稿\双热点基因\双热点基因\pilot分析\figures\signature_lasso_TDS.csv'

TDS_GENES = ['DIO1','DIO2','DUOX1','DUOX2','FOXE1','GLIS3','NKX2-1','PAX8',
             'SLC26A4','SLC5A5','SLC5A8','TG','THRB','TPO','TSHR','TFF3']

def load_sample(path_mtx, path_feat, path_barc, sample):
    X = sio.mmread(path_mtx).tocsr().T  # cells x genes
    with gzip.open(path_feat, 'rt') as f:
        feat = [l.rstrip('\n').split('\t') for l in f]
    genes = [p[1] if len(p) >= 2 else p[0] for p in feat]
    with gzip.open(path_barc, 'rt') as f:
        barcs = [l.strip().split('\t')[0] for l in f]
    a = ad.AnnData(X=X, var=pd.DataFrame(index=pd.Index(genes, dtype=str)),
                   obs=pd.DataFrame(index=[f'{sample}|{b}' for b in barcs]))
    a.obs['sample'] = sample
    a.var_names_make_unique()
    return a

# ---------- 1. load all samples ----------
adatas = []
for mtx in sorted(glob.glob(os.path.join(DATA, '*_matrix.mtx.gz'))):
    base = mtx[:-len('_matrix.mtx.gz')]
    sample = os.path.basename(base).split('_', 1)[1]  # PTC1_T etc.
    gsm = os.path.basename(base).split('_')[0]
    # load only complete triplets with .ok markers
    if not all(os.path.exists(base + '_' + k + '.ok') for k in ['barcodes.tsv.gz', 'features.tsv.gz', 'matrix.mtx.gz']):
        print('skipping incomplete sample:', sample, flush=True)
        continue
    a = load_sample(mtx, base + '_features.tsv.gz', base + '_barcodes.tsv.gz', sample)
    a.obs['gsm'] = gsm
    adatas.append(a)
    print(sample, a.shape, flush=True)

adata = ad.concat(adatas, join='outer', fill_value=0)
adata.X = sp.csr_matrix(adata.X)
adata.obs['patient'] = adata.obs['sample'].str.extract(r'(PTC\d+)')
adata.obs['tissue'] = adata.obs['sample'].str.extract(r'PTC\d+_(\w+)')
adata.obs['tissue'] = adata.obs['tissue'].replace({'LeftLN': 'LN', 'RightLN': 'LN'})
print('merged:', adata.shape, flush=True)

# ---------- 2. QC ----------
adata.var['mt'] = adata.var_names.str.startswith('MT-')
sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], inplace=True)
sc.pp.filter_cells(adata, min_genes=200)
adata = adata[(adata.obs.n_genes_by_counts < 6000) & (adata.obs.pct_counts_mt < 20)].copy()
print('post-QC:', adata.shape, flush=True)

sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.raw = adata

# ---------- 3. dimensionality reduction (HVG only, avoid densifying) ----------
sc.pp.highly_variable_genes(adata, n_top_genes=3000, batch_key='sample')
hvg = adata.var[adata.var.highly_variable].index
print('HVG:', len(hvg), flush=True)
am = adata[:, hvg].copy()
sc.pp.scale(am, max_value=10)
am.X = am.X.astype(np.float32)
sc.pp.pca(am, n_comps=50)
adata.obsm['X_pca'] = am.obsm['X_pca']
sc.pp.neighbors(adata, n_pcs=30)
sc.tl.leiden(adata, resolution=0.8)
sc.tl.umap(adata)
del am

# ---------- 4. cell-type annotation (canonical marker scores) ----------
MARKERS = {
    'Thyrocyte':   ['TG', 'TPO', 'SLC5A5', 'PAX8', 'NKX2-1', 'FOXE1', 'TSHR'],
    'T cell':      ['CD3D', 'CD3E', 'CD3G', 'TRAC'],
    'B cell':      ['CD79A', 'MS4A1', 'CD19', 'BANK1'],
    'Myeloid':     ['LYZ', 'CD68', 'CD14', 'S100A8', 'LST1'],
    'Fibroblast':  ['COL1A1', 'DCN', 'COL3A1', 'LUM'],
    'Endothelial': ['PECAM1', 'VWF', 'KDR', 'CLDN5'],
    'NK':          ['GNLY', 'NKG7', 'KLRD1'],
}
for ct, gs in MARKERS.items():
    use = [g for g in gs if g in adata.var_names]
    sc.tl.score_genes(adata, use, score_name='mk_' + ct, use_raw=True)
mk_cols = ['mk_' + ct for ct in MARKERS]
cl_profile = adata.obs.groupby('leiden')[mk_cols].mean()
cl2ct = {cl: c.replace('mk_', '') for cl, c in cl_profile.idxmax(axis=1).items()}
adata.obs['celltype'] = adata.obs['leiden'].map(cl2ct)
print(adata.obs['celltype'].value_counts(), flush=True)

# ---------- 5. signature score + TDS ----------
sig = pd.read_csv(SIG_CSV, index_col=0).iloc[:, 0]
sig = sig[sig.index.isin(adata.var_names)]
print('signature genes hit %d/47' % len(sig), flush=True)
tds_use = [g for g in TDS_GENES if g in adata.var_names]

def zmat(a, genes):
    X = a.raw[:, genes].X
    if sp.issparse(X): X = X.toarray()
    X = np.asarray(X, dtype=np.float32)
    mu, sd = X.mean(axis=0), X.std(axis=0)
    sd[sd == 0] = 1.0
    return (X - mu) / sd

adata.obs['sig_score'] = (zmat(adata, list(sig.index)) * sig.values.astype(np.float32)).sum(axis=1)
adata.obs['TDS'] = zmat(adata, tds_use).mean(axis=1)

# ---------- 6. analysis output ----------
df = adata.obs[['sample', 'patient', 'tissue', 'leiden', 'celltype', 'sig_score', 'TDS']].copy()
df.to_csv(r'D:\投稿\双热点基因\双热点基因\pilot分析\data\gse184362_scores.csv')

from scipy import stats
thy = df[df.celltype == 'Thyrocyte']
rho, p = stats.spearmanr(thy.sig_score, thy.TDS)
print('within-thyrocyte sig vs TDS: rho=%.3f P=%.2e (n=%d)' % (rho, p, len(thy)), flush=True)
print('\nthyrocyte medians by tissue:')
print(thy.groupby('tissue')[['sig_score', 'TDS']].median(), flush=True)
print('\nall cell types:')
print(df.groupby('celltype')[['sig_score', 'TDS']].median(), flush=True)

# ---------- 7. figures ----------
plt.rcParams['font.size'] = 10
fig, axes = plt.subplots(2, 2, figsize=(13, 11))
sc.pl.umap(adata, color='celltype', ax=axes[0, 0], show=False, legend_loc='on data', title='Cell types')
sc.pl.umap(adata, color='tissue', ax=axes[0, 1], show=False, title='Tissue of origin')
sc.pl.umap(adata, color='sig_score', ax=axes[1, 0], show=False, cmap='RdBu_r', title='m6A-coupled signature')
sc.pl.umap(adata, color='TDS', ax=axes[1, 1], show=False, cmap='RdBu_r', title='TDS (differentiation)')
plt.tight_layout(); plt.savefig(os.path.join(FIG, 'fig10_sc_umap.png'), dpi=150); plt.close()

# thyrocytes: tissue comparison + scatter
fig, axes = plt.subplots(1, 3, figsize=(16, 4.5))
order = ['P', 'T', 'LN', 'SC']
order = [o for o in order if o in thy.tissue.unique()]
pos = np.arange(len(order))
for i, t in enumerate(order):
    d = thy[thy.tissue == t]
    axes[0].boxplot([d.TDS], positions=[i], widths=0.5, showfliers=False)
    axes[1].boxplot([d.sig_score], positions=[i], widths=0.5, showfliers=False)
axes[0].set_xticks(pos, order); axes[0].set_title('Thyrocyte TDS by tissue')
axes[1].set_xticks(pos, order); axes[1].set_title('Thyrocyte signature by tissue')
axes[2].scatter(thy.sig_score, thy.TDS, s=1, alpha=0.15, c='grey')
axes[2].set_xlabel('m6A-coupled signature'); axes[2].set_ylabel('TDS')
axes[2].set_title('Thyrocytes: rho=%.2f, %s' % (rho, 'P<1e-300' if p == 0 else 'P=%.1e' % p))
plt.tight_layout(); plt.savefig(os.path.join(FIG, 'fig11_sc_thyrocyte.png'), dpi=150); plt.close()

# thyrocyte subclusters by (tissue, leiden)
sub = thy.groupby(['tissue', 'leiden']).agg(n=('TDS', 'size'), TDS=('TDS', 'median'), sig=('sig_score', 'median')).query('n>=20')
sub = sub.sort_values('TDS')
sub.to_csv(r'D:\投稿\双热点基因\双热点基因\pilot分析\data\gse184362_thyrocyte_subclusters.csv')
print('\nthyrocyte subclusters (ranked by TDS):'); print(sub, flush=True)

fig, ax = plt.subplots(figsize=(9, 5))
labels = ['%s|cl%s' % (i[0], i[1]) for i in sub.index]
ax.bar(range(len(sub)), sub.TDS, color=['#d94f4f' if s == 'SC' else '#888' for s in sub.index.get_level_values(0)])
ax.set_xticks(range(len(sub)), labels, rotation=90); ax.set_ylabel('median TDS')
ax.set_title('Thyrocyte subclusters ranked by TDS (red = RAIR subcutaneous mets)')
plt.tight_layout(); plt.savefig(os.path.join(FIG, 'fig12_sc_subclusters.png'), dpi=150); plt.close()

adata.write(r'D:\投稿\双热点基因\双热点基因\pilot分析\data\gse184362_processed.h5ad')
print('DONE', flush=True)
