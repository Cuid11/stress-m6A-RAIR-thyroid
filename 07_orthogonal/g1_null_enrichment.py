# -*- coding: utf-8 -*-
"""G1: null-signature RM2Target CLIP-enrichment control.

The stored permutation CSVs (permutation_null.csv / permutation_matched_null.csv)
kept only rho / n_cand, not the gene sets. This script rebuilds the exact null
gene sets (seed=42, same RNG call order as permutation_and_coverage.py and
permutation_matched.py), re-runs the identical pipeline to obtain each null
SIGNATURE (nonzero LassoCV coefficients), then tests RM2Target CLIP-tier
enrichment for every null signature.

Verdict logic: if null signatures are also fully CLIP-enriched -> the 47/47
result reflects generic machinery proximity (downgrade wording); if not ->
upgrade to strongest orthogonal evidence.

Additional control: expression-matched 47-gene nulls (1000 draws matched on
TCGA expression decile) to address the reviewer-noted confound that highly
expressed genes attract more CLIP records.

Outputs:
  figures/g1_null_enrichment.csv
  figures/g1_null_enrichment_summary.txt
"""
import gzip, sys
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import hypergeom
from sklearn.linear_model import LassoCV
from sklearn.preprocessing import StandardScaler

FIG = sys.argv[1] if len(sys.argv) > 1 else "../figures"
DATA = sys.argv[2] if len(sys.argv) > 2 else "../data"
CLIP_CSV = sys.argv[3] if len(sys.argv) > 3 else "../data/rm2target/Binding_CLIP_hg38_Homo_sapiens_m6A.csv"
TDS16 = ["DIO1", "DIO2", "DUOX1", "DUOX2", "FOXE1", "GLIS3", "NKX2-1", "PAX8",
         "SLC26A4", "SLC5A5", "SLC5A8", "TG", "THRB", "TPO", "TSHR", "TFF3"]
M6A_REG = ["METTL3", "METTL14", "METTL16", "WTAP", "KIAA1429", "RBM15", "RBM15B", "ZC3H13", "CBLL1", "PCIF1",
           "FTO", "ALKBH5", "YTHDF1", "YTHDF2", "YTHDF3", "YTHDC1", "YTHDC2", "IGF2BP1", "IGF2BP2", "IGF2BP3",
           "HNRNPA2B1", "HNRNPC", "RBMX", "LRPPRC", "FMR1", "ELAVL1"]
M6A27 = ["METTL3", "METTL14", "METTL16", "WTAP", "VIRMA", "RBM15", "RBM15B",
         "ZC3H13", "CBLL1", "PCIF1", "FTO", "ALKBH5", "YTHDF1", "YTHDF2",
         "YTHDF3", "YTHDC1", "YTHDC2", "IGF2BP1", "IGF2BP2", "IGF2BP3",
         "HNRNPA2B1", "HNRNPC", "HNRNPG", "RBMX", "LRPPRC", "FMR1", "ELAVL1"]

print("loading TCGA ...", flush=True)
with gzip.open(f"{DATA}/THCA_HiSeqV2.gz", "rt") as f:
    expr = pd.read_csv(f, sep="\t", index_col=0)
expr.index = expr.index.astype(str).str.split("|").str[0]
expr = expr[~expr.index.duplicated(keep="first")]
tumor = [c for c in expr.columns if len(c) >= 15 and c[13:15] == "01"]
X = expr[tumor]
zX = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1), axis=0)
TDS = zX.loc[[g for g in TDS16 if g in zX.index]].mean(axis=0)

srg = set(open(f"{DATA}/SRG_list.txt").read().split())
reg_avail = [g for g in M6A_REG if g in zX.index]
reg_z = zX.loc[reg_avail]

# --- precompute rank matrix for vectorized Spearman screening ---
print("precomputing ranks ...", flush=True)
vals = zX.values
rk_all = stats.rankdata(vals, axis=1)
rk_all = rk_all - rk_all.mean(axis=1, keepdims=True)
norm_all = np.linalg.norm(rk_all, axis=1)
gene_pos = {g: i for i, g in enumerate(zX.index)}
rk_reg = rk_all[[gene_pos[g] for g in reg_avail]]
norm_reg = norm_all[[gene_pos[g] for g in reg_avail]]

def screen_vectorized(gene_set):
    """genes in gene_set with max |Spearman rho| vs any regulator >= 0.4"""
    genes_ok = [g for g in gene_set if g in gene_pos and g not in reg_avail]
    idx = [gene_pos[g] for g in genes_ok]
    if not idx:
        return []
    R = rk_all[idx]
    num = R @ rk_reg.T  # n_genes x n_reg
    den = np.outer(norm_all[idx], norm_reg)
    cors = num / den
    keep = np.abs(cors).max(axis=1) >= 0.4
    return [g for g, k in zip(genes_ok, keep) if k]

def pipeline_signature(gene_set):
    """screen -> LassoCV -> (rho, n_cand, signature_genes)."""
    rows = screen_vectorized(gene_set)
    if len(rows) < 10:
        return np.nan, len(rows), []
    Xs = StandardScaler().fit_transform(zX.loc[rows].T.values)
    lasso = LassoCV(cv=10, random_state=42, max_iter=10000).fit(Xs, TDS.values)
    coef = pd.Series(lasso.coef_, index=rows)
    sel = coef[coef != 0]
    if len(sel) == 0:
        return np.nan, len(rows), []
    sig = (zX.loc[sel.index].T * sel).sum(axis=1)
    return stats.spearmanr(sig, TDS)[0], len(rows), list(sel.index)

# --- CLIP enrichment setup ---
print("loading RM2Target CLIP ...", flush=True)
bg = set(g.upper() for g in zX.index)
clip = pd.read_csv(CLIP_CSV, usecols=["wer", "target_gene"])
clip["tg"] = clip.target_gene.str.upper()
sub = clip[clip.wer.isin(M6A27)]
clip_tg = set(sub.tg) & bg
N = len(bg)
M = len(clip_tg)
print(f"background N={N}, CLIP targets in bg M={M}", flush=True)

real_sig = pd.read_csv(f"{FIG}/signature_lasso_TDS.csv", index_col=0)
real_genes = [g.upper() for g in real_sig.index]
k_real = len(set(real_genes) & clip_tg)
p_real = hypergeom.sf(k_real - 1, N, M, len(real_genes))
print(f"real signature: {k_real}/{len(real_genes)} CLIP targets, P={p_real:.3g}", flush=True)

def enrich(gene_list):
    gs = set(g.upper() for g in gene_list)
    k = len(gs & clip_tg)
    n = len(gs)
    p = hypergeom.sf(k - 1, N, M, n) if n > 0 and k > 0 else 1.0
    return k, n, p

records = []

# ============ 1. random null (exact RNG order of permutation_and_coverage.py) ============
print("\n=== random null rebuild ===", flush=True)
pool = [g for g in zX.index if g not in reg_avail]
srg_in_rand = [g for g in srg if g in zX.index]
rng = np.random.default_rng(42)
rhos_rand = []
for b in range(200):
    gs = rng.choice(pool, size=len(srg_in_rand), replace=False).tolist()
    r, n, sig_genes = pipeline_signature(gs)
    rhos_rand.append(r)
    if sig_genes:
        k, nn, p = enrich(sig_genes)
        records.append(dict(null_type="random", it=b, rho=r, n_cand=n,
                            n_sig=nn, k_clip=k, frac=k / nn, hyper_p=p))
    if (b + 1) % 25 == 0:
        print(f"random {b+1}/200 (median rho so far={np.nanmedian(rhos_rand):.3f})", flush=True)
sr_rand = pd.Series(rhos_rand).dropna()
print(f"random null rho: median={sr_rand.median():.3f} q95={sr_rand.quantile(0.95):.3f} max={sr_rand.max():.3f} "
      f"(expect ~0.93 median per stored CSV)", flush=True)

# ============ 2. TDS-matched null (exact RNG order of permutation_matched.py) ============
print("\n=== TDS-matched null rebuild ===", flush=True)
srg_in_m = [g for g in srg if g in zX.index and g not in reg_avail]
tds_v = TDS.values
rk_g = rk_all  # already centered
rk_t = stats.rankdata(tds_v)
rt = rk_t - rk_t.mean()
rho_tds = pd.Series((rk_g @ rt) / (norm_all * np.linalg.norm(rt)), index=zX.index)
abs_rho = rho_tds.abs()
bins = pd.qcut(abs_rho, 20, labels=False, duplicates="drop")
pool_mask = (~zX.index.isin(srg)) & (~zX.index.isin(reg_avail))
rng2 = np.random.default_rng(42)

def matched_set():
    out = []
    for g in srg_in_m:
        b = bins.loc[g]
        cand = zX.index[(bins == b) & pool_mask]
        out.append(rng2.choice(cand))
    return list(out)

rhos_m = []
for b in range(200):
    gs = matched_set()
    r, n, sig_genes = pipeline_signature(gs)
    rhos_m.append(r)
    if sig_genes:
        k, nn, p = enrich(sig_genes)
        records.append(dict(null_type="tds_matched", it=b, rho=r, n_cand=n,
                            n_sig=nn, k_clip=k, frac=k / nn, hyper_p=p))
    if (b + 1) % 25 == 0:
        print(f"matched {b+1}/200 (median rho so far={np.nanmedian(rhos_m):.3f})", flush=True)
sr_m = pd.Series(rhos_m).dropna()
print(f"matched null rho: median={sr_m.median():.3f} q95={sr_m.quantile(0.95):.3f} max={sr_m.max():.3f} "
      f"(expect ~0.94 median per stored CSV)", flush=True)

# ============ 3. expression-matched 47-gene null (1000 draws) ============
print("\n=== expression-matched null ===", flush=True)
mean_expr = X.mean(axis=1)
expr_dec = pd.qcut(mean_expr, 10, labels=False)
sig_set = set(real_sig.index)
rng3 = np.random.default_rng(42)
ks = []
for b in range(1000):
    drawn = []
    for g in real_sig.index:
        d = expr_dec.loc[g]
        cand = zX.index[(expr_dec == d) & (~zX.index.isin(sig_set))]
        drawn.append(rng3.choice(cand))
    k, nn, p = enrich(drawn)
    ks.append((k, p))
    records.append(dict(null_type="expr_matched", it=b, rho=np.nan, n_cand=47,
                        n_sig=47, k_clip=k, frac=k / 47.0, hyper_p=p))
ks = np.array(ks)
emp_p = (np.sum(ks[:, 0] >= k_real) + 1) / (len(ks) + 1)
print(f"expr-matched null: median k={np.median(ks[:, 0]):.0f}/47, max={ks[:, 0].max():.0f}, "
      f"empirical P(k>=47)={emp_p:.4f}", flush=True)

# ============ output ============
out = pd.DataFrame(records)
out.to_csv(f"{FIG}/g1_null_enrichment.csv", index=False)

lines = []
lines.append(f"real signature: {k_real}/{len(real_genes)} CLIP targets, hypergeom P={p_real:.3g}")
lines.append(f"background N={N}, CLIP targets M={M}, expected hits for n=47: {47*M/N:.1f}")
for t in ["random", "tds_matched", "expr_matched"]:
    s = out[out.null_type == t]
    lines.append(f"\n[{t}] n_nulls_with_signature={len(s)}")
    lines.append(f"  k_clip: median={s.k_clip.median():.0f}, mean={s.k_clip.mean():.1f}, "
                 f"q95={s.k_clip.quantile(0.95):.0f}, max={s.k_clip.max():.0f}")
    lines.append(f"  frac:   median={s.frac.median():.3f}, mean={s.frac.mean():.3f}, max={s.frac.max():.3f}")
    lines.append(f"  hyper_p: median={s.hyper_p.median():.3g}, "
                 f"share P<0.05: {(s.hyper_p < 0.05).mean():.2%}, "
                 f"share P<={p_real:.2g}: {(s.hyper_p <= p_real).mean():.2%}")
    if t == "expr_matched":
        lines.append(f"  empirical P(k>={k_real})={emp_p:.4f}")
txt = "\n".join(lines)
with open(f"{FIG}/g1_null_enrichment_summary.txt", "w") as fh:
    fh.write(txt + "\n")
print("\n" + txt, flush=True)
print("DONE", flush=True)
