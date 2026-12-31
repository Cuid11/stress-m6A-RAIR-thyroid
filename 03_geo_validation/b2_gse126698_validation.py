"""B2: second independent validation of the m6A-coupled signature in GSE126698
(N=6 / PTC=6 / FTC=6 / ATC=10, 28 samples analyzed; total RNA-seq FPM, log2(FPM+1))."""
import gzip, io
import pandas as pd, numpy as np
from scipy.stats import spearmanr, kruskal, mannwhitneyu
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = r"D:\投稿\双热点基因\双热点基因"
FIG = BASE + r"\pilot分析\figures"

with gzip.open(BASE + r"\pilot分析\data\gse126698\GSE126698_DE_Thyroid_totalRNA_all.csv.gz",
               'rt', encoding='utf-8', errors='replace') as f:
    df = pd.read_csv(f)
print('raw:', df.shape)

samp_cols = [c for c in df.columns if c.endswith('.FPM')]
ex = df.set_index('names')[samp_cols]
ex = ex[~ex.index.duplicated(keep='first')]
ex.columns = [c.replace('.FPM', '') for c in ex.columns]
ex = np.log2(ex + 1)
print('gene-level log2(FPM+1):', ex.shape)

grp = pd.Series({c: ('ATC' if c.startswith('A') else
                     'FTC' if c.startswith('F') else
                     'PTC' if c.startswith('P') else 'N') for c in ex.columns})
print(grp.value_counts())

# ---- signature score ----
sig = pd.read_csv(FIG + r"\signature_lasso_TDS.csv", index_col=0).iloc[:, 0]
sig.index = sig.index.str.upper()
avail = sig.index.intersection(ex.index.str.upper())
exu = ex.copy(); exu.index = ex.index.str.upper()
score = exu.loc[avail].T.mul(sig.loc[avail], axis=1).sum(axis=1)
print('signature genes available:', len(avail), '/', len(sig))

# ---- TDS ----
TDS16 = ['DIO1','DIO2','DUOX1','DUOX2','FOXE1','GLIS3','NKX2-1','PAX8',
         'SLC26A4','SLC5A5','SLC5A8','TG','THRB','TPO','TSHR','TFF3']
tds_avail = [g for g in TDS16 if g in exu.index]
tds = exu.loc[tds_avail].mean(axis=0)
print('TDS genes available:', len(tds_avail), '/16')

out = pd.DataFrame({'group': grp, 'sig_score': score, 'TDS': tds})
out.to_csv(FIG + r"\gse126698_scores.csv")
order = ['N', 'PTC', 'FTC', 'ATC']
print(out.groupby('group')[['sig_score', 'TDS']].median().reindex(order))

r, p = spearmanr(out.sig_score, out.TDS)
print(f'ALL (n={len(out)}): sig vs TDS ρ={r:+.3f}, P={p:.2e}')
ptc = out[out.group == 'PTC']
if len(ptc) >= 4:
    rp, pp = spearmanr(ptc.sig_score, ptc.TDS)
    print(f'PTC only (n={len(ptc)}): rho={rp:+.3f}, P={pp:.2e}')
H, pk = kruskal(*[out[out.group == g].TDS for g in order])
print(f'TDS across N/PTC/FTC/ATC: Kruskal P={pk:.2e}')
# differentiation gradient: TDS should fall N>PTC>FTC>ATC
u1, p1 = mannwhitneyu(out[out.group == 'N'].TDS, out[out.group == 'ATC'].TDS)
print(f'N vs ATC TDS: P={p1:.2e}')
Hs, ps = kruskal(*[out[out.group == g].sig_score for g in order])
print(f'sig across groups: Kruskal P={ps:.2e}')

# ---- figure ----
colors = {'N': '#4daf4a', 'PTC': '#377eb8', 'FTC': '#ff7f00', 'ATC': '#e41a1c'}
fig, axes = plt.subplots(1, 2, figsize=(8, 3.4))
for ax, col, ylab in [(axes[0], 'TDS', 'Thyroid differentiation score'),
                      (axes[1], 'sig_score', 'm6A-coupled signature score')]:
    for j, g in enumerate(order):
        v = out[out.group == g][col]
        ax.boxplot(v, positions=[j], widths=0.5, showfliers=False,
                   boxprops=dict(color=colors[g]), medianprops=dict(color='k'),
                   whiskerprops=dict(color=colors[g]), capprops=dict(color=colors[g]))
        ax.scatter(np.full(len(v), j) + np.linspace(-0.12, 0.12, len(v)), v,
                   s=16, alpha=0.8, color=colors[g])
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order)
    ax.set_ylabel(ylab)
axes[0].set_title(f'GSE126698 (n={len(out)})\nKruskal P={pk:.1e}', fontsize=9)
axes[1].set_title(f'sig vs TDS ρ={r:+.2f}, P={p:.1e}', fontsize=9)
fig.tight_layout()
fig.savefig(FIG + r"\gse126698_validation.png", dpi=300)
print('figure saved')
