"""A1 site-level m6A evidence: CLIP peak region distribution, 3'UTR enrichment
vs expression-matched background, TDS-core-gene site mapping, evidence depth.

Inputs:
  data/rm2target/Binding_CLIP_hg38_Homo_sapiens_m6A.csv  (1.8M site-level rows)
  pilot分析/figures/signature_lasso_TDS.csv              (47-gene LASSO signature)
  pilot分析/data/THCA_HiSeqV2.gz                         (TCGA-THCA expression)
Outputs (pilot分析/figures/):
  tableS3_site_detail.csv        per-gene site/region/experiment counts
  figS3_site_level.png           3-panel figure
  a1_site_level_summary.txt      key stats for the manuscript
"""
import re, gzip
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

rng = np.random.default_rng(42)
FIG = "pilot分析/figures"
M6A27 = ["METTL3", "METTL14", "METTL16", "WTAP", "VIRMA", "RBM15", "RBM15B",
         "ZC3H13", "CBLL1", "PCIF1", "FTO", "ALKBH5", "YTHDF1", "YTHDF2",
         "YTHDF3", "YTHDC1", "YTHDC2", "IGF2BP1", "IGF2BP2", "IGF2BP3",
         "HNRNPA2B1", "HNRNPC", "HNRNPG", "RBMX", "LRPPRC", "FMR1", "ELAVL1"]
TDS_CORE = ["SLC5A5", "PAX8", "TG", "TSHR", "TPO", "NKX2-1"]

sig = pd.read_csv(f"{FIG}/signature_lasso_TDS.csv", index_col=0)
sig.columns = ["coef"]
SIG = [g.upper() for g in sig.index]

def region(ann):
    a = str(ann)
    if a.startswith("3'"): return "3'UTR"
    if a.startswith("5'"): return "5'UTR"
    if a.startswith("exon"): return "exon"
    if a.startswith("intron"): return "intron"
    if a.startswith("promoter"): return "promoter-TSS"
    if a.startswith("TTS"): return "TTS"
    if a.startswith("non-coding"): return "non-coding"
    if a.startswith("Intergenic"): return "intergenic"
    return "other"

# ---- load CLIP sites (m6A, 27 regulators, protein-coding targets) ----
use = ["wer", "target_gene", "cell_line", "pmid", "gse_id", "annotation",
       "gene_type", "analysis_id", "modification"]
df = pd.read_csv("data/rm2target/Binding_CLIP_hg38_Homo_sapiens_m6A.csv",
                 usecols=use)
df = df[df.modification.str.contains("m6A", na=False)]
df = df[df.wer.isin(M6A27)]
df["tg"] = df.target_gene.str.upper()
df["region"] = df.annotation.map(region)
pc = df[df.gene_type == "protein-coding"]
print(f"sites total={len(df)}, protein-coding={len(pc)}, "
      f"signature-gene sites={pc.tg.isin(SIG).sum()}")

# ---- per-gene table (Table S3) ----
gsub = pc[pc.tg.isin(SIG)]
rows = []
for g in SIG:
    s = gsub[gsub.tg == g]
    reg = s.region.value_counts()
    rows.append(dict(
        gene=g, n_sites=len(s),
        n_3utr=int(reg.get("3'UTR", 0)), n_5utr=int(reg.get("5'UTR", 0)),
        n_exon=int(reg.get("exon", 0)), n_intron=int(reg.get("intron", 0)),
        frac_3utr=reg.get("3'UTR", 0) / max(len(s), 1),
        n_experiments=s.analysis_id.nunique(), n_gse=s.gse_id.nunique(),
        n_cell_lines=s.cell_line.nunique(), n_pmids=s.pmid.nunique(),
        n_regulators=s.wer.nunique(),
        top_regulators=", ".join(s.wer.value_counts().head(3).index)))
tab = pd.DataFrame(rows).sort_values("n_sites", ascending=False)
tab.to_csv(f"{FIG}/tableS3_site_detail.csv", index=False)

# ---- TCGA expression for matched background ----
with gzip.open("pilot分析/data/THCA_HiSeqV2.gz", "rt") as f:
    ex = pd.read_csv(f, sep="\t", index_col=0)
ex.index = [x.split("|")[0].upper() for x in ex.index]
tum = [c for c in ex.columns if c.endswith("01")]
mean_ex = ex[tum].mean(axis=1)

bg_genes = sorted(set(pc.tg) & set(mean_ex.index))
sig_in_bg = [g for g in SIG if g in bg_genes]
print(f"background genes with CLIP+expression: {len(bg_genes)}; "
      f"signature covered: {len(sig_in_bg)}/47")

# expression deciles over background
q = pd.qcut(mean_ex[bg_genes], 10, labels=False, duplicates="drop")
decile = dict(zip(bg_genes, q))

# 3'UTR fraction of a gene set (site-level, pooled)
def frac3(genes):
    s = pc[pc.tg.isin(genes)]
    return (s.region == "3'UTR").sum() / max(len(s), 1), len(s)

obs, n_obs = frac3(sig_in_bg)
null = []
by_dec = {}
for g in bg_genes:
    by_dec.setdefault(decile[g], []).append(g)
for _ in range(1000):
    pick = []
    for g in sig_in_bg:
        pool = by_dec[decile[g]]
        pick.append(pool[rng.integers(len(pool))])
    null.append(frac3(pick)[0])
null = np.array(null)
p_emp = (1 + (null >= obs).sum()) / 1001
bg_all, n_bg_all = frac3(bg_genes)

# ---- TDS core gene mapping ----
tds = pc[pc.tg.isin(TDS_CORE)]
tds_piv = tds.pivot_table(index="tg", columns="wer", values="region",
                          aggfunc="count", fill_value=0)
tds_piv = tds_piv.reindex(TDS_CORE).fillna(0).astype(int)
tds_reg = tds.groupby(["tg", "region"]).size().unstack(fill_value=0)

# ---- depth vs |coef| consistency ----
depth = tab.set_index("gene").n_experiments.reindex(SIG)
rho_d, p_d = spearmanr(depth, sig.coef.abs())

# ---- Figure S3 ----
fig, axes = plt.subplots(1, 3, figsize=(16, 5.5),
                         gridspec_kw=dict(width_ratios=[1.6, 1, 1]))
cats = ["3'UTR", "5'UTR", "exon", "intron", "promoter-TSS", "TTS"]
cols = ["#cb181d", "#fb6a4a", "#9ecae1", "#c7e9c0", "#d9d9d9", "#bdbdbd"]
order = sig.index  # LASSO order
M = np.zeros((len(order), len(cats)))
for i, g in enumerate(order):
    s = gsub[gsub.tg == g.upper()]
    vc = s.region.value_counts()
    tot = max(len(s), 1)
    for j, c in enumerate(cats):
        M[i, j] = vc.get(c, 0) / tot
ax = axes[0]
bot = np.zeros(len(order))
for j, c in enumerate(cats):
    ax.bar(range(len(order)), M[:, j], bottom=bot, color=cols[j], label=c,
           width=0.85)
    bot += M[:, j]
ax.set_xticks(range(len(order)))
ax.set_xticklabels(order, rotation=90, fontsize=5.5)
ax.set_ylabel("Fraction of CLIP sites")
ax.set_title("A  Site-level region distribution (47 signature genes)",
             fontsize=10, loc="left")
ax.legend(fontsize=7, ncol=2, frameon=False, loc="upper center",
          bbox_to_anchor=(0.5, -0.28))
ax.set_ylim(0, 1)

ax = axes[1]
ax.hist(null, bins=40, color="#d9d9d9", edgecolor="white")
ax.axvline(obs, color="#cb181d", lw=2,
           label=f"signature = {obs:.3f}")
ax.axvline(bg_all, color="#4292c6", lw=1.5, ls="--",
           label=f"all CLIP targets = {bg_all:.3f}")
ax.set_xlabel("3'UTR fraction of CLIP sites")
ax.set_ylabel("Permutations (n=1000)")
ax.set_title(f"B  3'UTR enrichment vs expression-matched null\n"
             f"(empirical P={p_emp:.3g})", fontsize=10, loc="left")
ax.legend(fontsize=8, frameon=False)

ax = axes[2]
keep = tds_piv.columns[(tds_piv > 0).any()]
im = ax.imshow(np.log1p(tds_piv[keep].values), aspect="auto",
               cmap="Reds")
ax.set_xticks(range(len(keep)))
ax.set_xticklabels(keep, rotation=45, ha="right", fontsize=8)
ax.set_yticks(range(len(TDS_CORE)))
ax.set_yticklabels(TDS_CORE, fontsize=9)
for i in range(len(TDS_CORE)):
    for j, c in enumerate(keep):
        v = tds_piv.loc[TDS_CORE[i], c]
        if v:
            ax.text(j, i, str(v), ha="center", va="center", fontsize=7,
                    color="white" if np.log1p(v) > im.get_array().max() / 2
                    else "black")
ax.set_title("C  CLIP sites on thyroid-differentiation\n"
             "core transcripts (count, log scale)", fontsize=10, loc="left")
plt.tight_layout()
plt.savefig(f"{FIG}/figS3_site_level.png", dpi=180)

with open(f"{FIG}/a1_site_level_summary.txt", "w") as fh:
    fh.write(f"signature sites (protein-coding, m6A, 27 WERs): {n_obs}\n"
             f"signature 3'UTR fraction: {obs:.4f}\n"
             f"all-CLIP-targets 3'UTR fraction: {bg_all:.4f} (n={n_bg_all})\n"
             f"expression-matched null: mean={null.mean():.4f} "
             f"95% CI [{np.percentile(null,2.5):.4f}, "
             f"{np.percentile(null,97.5):.4f}], empirical P={p_emp:.4g}\n"
             f"TDS core sites: {len(tds)} across "
             f"{tds.tg.nunique()}/6 genes, {tds.wer.nunique()} regulators\n"
             f"depth vs |coef|: Spearman rho={rho_d:.3f}, P={p_d:.3g}\n")
print(open(f"{FIG}/a1_site_level_summary.txt").read())
print("TDS pivot:\n", tds_piv[keep].to_string())
print("\nTDS regions:\n", tds_reg.to_string())
