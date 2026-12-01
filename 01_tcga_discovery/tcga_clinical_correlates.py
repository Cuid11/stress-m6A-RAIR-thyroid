# -*- coding: utf-8 -*-
"""Clinical correlates of the signature in TCGA-THCA (Fig. 6, Table 2, Table S7).

Endpoints:
  - number_of_lymphnodes_positive_by_he (continuous, n=389)
  - pathologic_stage ordinal trend (I/II/III/IV, n=503)
  - high nodal burden (>=5 positive nodes) logistic model
  - Stage III/IV logistic model
Key question: does the signature carry clinical information beyond TDS
(i.e. is it more than a differentiation surrogate)?
"""
import gzip
import json
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = "pilot分析/data"
FIG = "pilot分析/figures"
TDS16 = ["DIO1","DIO2","DUOX1","DUOX2","FOXE1","GLIS3","NKX2-1","PAX8",
         "SLC26A4","SLC5A5","SLC5A8","TG","THRB","TPO","TSHR","TFF3"]

# ---------- expression & scores ----------
with gzip.open(f"{DATA}/THCA_HiSeqV2.gz", "rt") as f:
    expr = pd.read_csv(f, sep="\t", index_col=0)
expr.index = expr.index.astype(str).str.split("|").str[0]
expr = expr[~expr.index.duplicated(keep="first")]
tumor = [c for c in expr.columns if len(c) >= 15 and c[13:15] == "01"]
X = expr[tumor]
zX = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1), axis=0)
TDS = zX.loc[[g for g in TDS16 if g in zX.index]].mean(axis=0)

sig18 = pd.read_csv(f"{FIG}/signature_reduced.csv", index_col=0).iloc[:, 0]
sig47 = pd.read_csv(f"{FIG}/signature_lasso_TDS.csv", index_col=0).iloc[:, 0]
S18 = (zX.loc[sig18.index].T * sig18).sum(axis=1)
S47 = (zX.loc[sig47.index].T * sig47).sum(axis=1)

# ---------- clinical ----------
clin = pd.read_csv(f"{DATA}/THCA_clinicalMatrix", sep="\t", low_memory=False)
clin = clin[clin["sample_type"] == "Primary Tumor"].set_index("sampleID")
mut = json.load(open(f"{DATA}/tcga_thca_braf_ras.json"))

def stage_ord(s):
    if not isinstance(s, str):
        return np.nan
    if s.startswith("Stage IVA") or s.startswith("Stage IVB") or s.startswith("Stage IVC") or s == "Stage IV":
        return 4
    if s.startswith("Stage III"):
        return 3
    if s.startswith("Stage II"):
        return 2
    if s.startswith("Stage I"):
        return 1
    return np.nan

df = pd.DataFrame({
    "sig18": S18, "sig47": S47, "TDS": TDS,
    "ln_pos": clin["number_of_lymphnodes_positive_by_he"],
    "stage_ord": clin["pathologic_stage"].map(stage_ord),
    "age": pd.to_numeric(clin["age_at_initial_pathologic_diagnosis"], errors="coerce"),
    "male": (clin["gender"] == "MALE").astype(float),
}).dropna(subset=["sig18"])
df["BRAF"] = pd.Series({s: int(any(m.startswith("BRAF") for m in mut.get(s, []))) for s in df.index})
df["RAS"] = pd.Series({s: int(any(m.split(":")[0] in ("HRAS","KRAS","NRAS") for m in mut.get(s, []))) for s in df.index})
df["stage34"] = (df["stage_ord"] >= 3).astype(float).where(df["stage_ord"].notna())
df["ln5"] = (df["ln_pos"] >= 5).astype(float).where(df["ln_pos"].notna())
print(f"merged tumors: {len(df)}; LN data: {df.ln_pos.notna().sum()}; "
      f"stage data: {df.stage_ord.notna().sum()}")

def partial_spearman(x, y, covs):
    """rank-based partial correlation: Spearman of residuals after
    regressing ranks on covariates."""
    rx = pd.Series(stats.rankdata(x), index=x.index)
    ry = pd.Series(stats.rankdata(y), index=y.index)
    C = sm.add_constant(covs)
    rx_r = rx - sm.OLS(rx, C).fit().predict()
    ry_r = ry - sm.OLS(ry, C).fit().predict()
    return stats.spearmanr(rx_r, ry_r)

out = {}

# ---------- 1. LN-positive count ----------
d = df.dropna(subset=["ln_pos"])
r, p = stats.spearmanr(d.sig18, d.ln_pos)
out["ln_spearman"] = dict(n=len(d), rho=r, P=p)
d2 = d.dropna(subset=["age", "stage_ord"])
covs = d2[["age", "male", "BRAF", "RAS", "stage_ord"]]
rp, pp = partial_spearman(d2.sig18, d2.ln_pos, covs)
out["ln_partial"] = dict(n=len(d2), rho=rp, P=pp)
# beyond TDS?
rp2, pp2 = partial_spearman(d2.sig18, d2.ln_pos, d2[["TDS"]])
out["ln_partial_TDS"] = dict(n=len(d2), rho=rp2, P=pp2)
rp3, pp3 = partial_spearman(d2.sig18, d2.ln_pos,
                            d2[["age", "male", "BRAF", "RAS", "stage_ord", "TDS"]])
out["ln_partial_full_TDS"] = dict(n=len(d2), rho=rp3, P=pp3)

# ---------- 2. stage trend ----------
d = df.dropna(subset=["stage_ord"])
r, p = stats.spearmanr(d.sig18, d.stage_ord)
out["stage_spearman"] = dict(n=len(d), rho=r, P=p)
grp = [d.loc[d.stage_ord == s, "sig18"] for s in (1, 2, 3, 4)]
H, pk = stats.kruskal(*grp)
out["stage_kw"] = dict(H=H, P=pk)

# ---------- 3. logistic: high signature (top quartile) ----------
def logit(endp, extra_covs, label):
    d = df.dropna(subset=[endp, "age", "stage_ord"])
    d = d.copy()
    q = d.sig18.quantile(0.75)
    d["high"] = (d.sig18 >= q).astype(int)
    Xd = sm.add_constant(d[["high", "age", "male", "BRAF", "RAS"] + extra_covs])
    m = sm.Logit(d[endp], Xd).fit(disp=0)
    orr = np.exp(m.params["high"]); ci = np.exp(m.conf_int().loc["high"])
    out[label] = dict(n=int(m.nobs), events=int(d[endp].sum()),
                      OR=orr, lo=ci[0], hi=ci[1], P=m.pvalues["high"])
    return d, m

d, m = logit("ln5", ["stage_ord"], "logit_ln5")
# same but adding TDS: does signature survive TDS adjustment?
d["high"] = (d.sig18 >= d.sig18.quantile(0.75)).astype(int)
Xd = sm.add_constant(d[["high", "TDS", "age", "male", "BRAF", "RAS", "stage_ord"]])
m2 = sm.Logit(d["ln5"], Xd).fit(disp=0)
orr = np.exp(m2.params["high"]); ci = np.exp(m2.conf_int().loc["high"])
out["logit_ln5_adjTDS"] = dict(n=int(m2.nobs), events=int(d.ln5.sum()),
                               OR=orr, lo=ci[0], hi=ci[1], P=m2.pvalues["high"])
# TDS's own term in that model (for the independence narrative)
orr_t = np.exp(m2.params["TDS"]); ci_t = np.exp(m2.conf_int().loc["TDS"])
out["logit_ln5_TDSterm"] = dict(OR=orr_t, lo=ci_t[0], hi=ci_t[1], P=m2.pvalues["TDS"])

logit("stage34", [], "logit_stage34")

# ---------- 4. 47-gene sensitivity ----------
d = df.dropna(subset=["ln_pos"])
r, p = stats.spearmanr(d.sig47, d.ln_pos)
out["ln_spearman_47"] = dict(n=len(d), rho=r, P=p)
d = df.dropna(subset=["stage_ord"])
r, p = stats.spearmanr(d.sig47, d.stage_ord)
out["stage_spearman_47"] = dict(n=len(d), rho=r, P=p)

# ---------- report ----------
print("\n=== clinical correlates (18-gene signature) ===")
for k, v in out.items():
    print(k, {kk: (round(vv, 4) if isinstance(vv, float) else vv)
              for kk, vv in v.items()})
pd.DataFrame(out).T.to_csv(f"{FIG}/table_c1_clinical_correlates.csv")

# ---------- figure ----------
fig, axes = plt.subplots(1, 3, figsize=(13, 4))
d = df.dropna(subset=["ln_pos"])
axes[0].scatter(d.sig18, d.ln_pos, s=6, alpha=0.35, color="#444444")
r, p = out["ln_spearman"]["rho"], out["ln_spearman"]["P"]
axes[0].set_xlabel("Signature score (18-gene)")
axes[0].set_ylabel("Positive lymph nodes (count)")
axes[0].set_title(f"A  LN burden\nSpearman rho={r:.3f}, P={p:.1e}", fontsize=10)

d = df.dropna(subset=["stage_ord"])
labels = ["I", "II", "III", "IV"]
data = [d.loc[d.stage_ord == s, "sig18"] for s in (1, 2, 3, 4)]
bp = axes[1].boxplot(data, tick_labels=labels, showfliers=False, widths=0.55,
                     patch_artist=True)
for b in bp["boxes"]:
    b.set_facecolor("#dbe7f3"); b.set_edgecolor("#33587a")
r, p = out["stage_spearman"]["rho"], out["stage_spearman"]["P"]
axes[1].set_xlabel("Pathologic stage")
axes[1].set_ylabel("Signature score (18-gene)")
axes[1].set_title(f"B  Stage trend\nSpearman rho={r:.3f}, P={p:.1e}", fontsize=10)

mods = [("logit_ln5", "LN >=5 (adj. stage)"),
        ("logit_ln5_adjTDS", "LN >=5 (+TDS adj.)"),
        ("logit_stage34", "Stage III/IV")]
ys = np.arange(len(mods))[::-1]
for y, (k, lab) in zip(ys, mods):
    v = out[k]
    axes[2].errorbar(v["OR"], y, xerr=[[v["OR"] - v["lo"]], [v["hi"] - v["OR"]]],
                     fmt="o", color="#7d2a28", capsize=3)
    axes[2].text(v["hi"] * 1.15, y, f"OR={v['OR']:.2f} ({v['lo']:.2f}-{v['hi']:.2f}), "
                 f"P={v['P']:.2g}", va="center", fontsize=8.5)
axes[2].axvline(1, color="grey", ls="--", lw=0.8)
axes[2].set_yticks(ys); axes[2].set_yticklabels([m[1] for m in mods], fontsize=9)
axes[2].set_xscale("log"); axes[2].set_xlabel("Odds ratio (top-quartile signature, log scale)")
axes[2].set_title("C  High signature vs clinical endpoints\n(multivariable logistic)",
                  fontsize=10)
axes[2].set_xlim(0.08, max(10, max(out[k]["hi"] for k, _ in mods) * 3))
plt.tight_layout()
plt.savefig(f"{FIG}/fig16_tcga_clinical.png", dpi=180)
print("\nfig16_tcga_clinical.png saved")
