# -*- coding: utf-8 -*-
"""NHANES 应激代理 vs 甲状腺癌：加权 Logistic 回归 + 森林图。"""
import os
import numpy as np
import pandas as pd
import statsmodels.api as sm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = r'D:\投稿\双热点基因\双热点基因\pilot分析'
df = pd.read_csv(os.path.join(BASE, 'data', 'NHANES', 'nhanes_merged.csv'))
print('总样本', len(df), flush=True)

# 分析集：18+、有权重
d = df[(df.age >= 18) & (df.wt7 > 0)].copy()
print('18+ n=%d, 甲状腺癌 %d' % (len(d), int(d.thy_ca.sum())), flush=True)

COV = ['age', 'sex', 'race', 'bmi', 'edu', 'cycle']

def fit(exposure, outcome='thy_ca', data=d, label=''):
    dd = data[[exposure, outcome, 'wt7'] + COV].dropna()
    dd = dd[dd[outcome].notna()]
    n_case = int(dd[outcome].sum())
    if n_case < 10 or dd[exposure].nunique() < 2:
        print('%-28s %s: 案例不足 (%d)' % (exposure, label, n_case), flush=True)
        return None
    X = pd.get_dummies(dd[COV + [exposure]], columns=['race', 'edu', 'cycle'], drop_first=True).astype(float)
    X = sm.add_constant(X)
    y = dd[outcome].astype(float)
    w = dd['wt7'] * len(dd) / dd['wt7'].sum()  # 归一化权重，保持有效样本量真实
    try:
        m = sm.GLM(y, X, family=sm.families.Binomial(), freq_weights=w).fit(cov_type='HC1')
    except Exception as e:
        print(exposure, 'fit err', e, flush=True)
        return None
    b = m.params[exposure]; se = m.bse[exposure]; p = m.pvalues[exposure]
    OR, lo, hi = np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)
    print('%-28s %-14s n=%6d case=%3d  OR=%.2f (%.2f-%.2f) P=%.3g' % (
        exposure, label, len(dd), n_case, OR, lo, hi, p), flush=True)
    return dict(exposure=exposure, label=label, n=len(dd), cases=n_case, OR=OR, lo=lo, hi=hi, p=p)

res = []
print('\n== 主要分析：甲状腺癌（自报）==', flush=True)
for e, lb in [('depress', 'PHQ-9>=10'), ('short_sleep', 'sleep<7h'), ('trouble_sleep', 'trouble sleeping'), ('sleepy_day', 'daytime sleepiness')]:
    r = fit(e, label=lb)
    if r: res.append(r)

print('\n== 性别分层 ==', flush=True)
for s, slb in [(1, 'male'), (2, 'female')]:
    r = fit('depress', data=d[d.sex == s], label='PHQ-9>=10 | ' + slb)
    if r: res.append(r)

print('\n== 敏感性：自报甲状腺疾病（含良性）==', flush=True)
r = fit('depress', outcome='thy_prob', label='PHQ-9>=10 | thyroid problems')
if r: res.append(r)
r = fit('short_sleep', outcome='thy_prob', label='sleep<7h | thyroid problems')
if r: res.append(r)

print('\n== 患病率粗描 ==', flush=True)
for e in ['depress', 'short_sleep', 'trouble_sleep']:
    dd = d[[e, 'thy_ca']].dropna()
    t = dd.groupby(e).thy_ca.agg(['count', 'sum', 'mean'])
    print(e, ':\n', (t.assign(pct=(t['mean'] * 100).round(2))), flush=True)

if res:
    rdf = pd.DataFrame(res)
    rdf.to_csv(os.path.join(BASE, 'data', 'NHANES', 'nhanes_results.csv'), index=False)
    fig, ax = plt.subplots(figsize=(7, 0.5 * len(rdf) + 1.5))
    ypos = np.arange(len(rdf))[::-1]
    ax.errorbar(rdf.OR, ypos, xerr=[rdf.OR - rdf.lo, rdf.hi - rdf.OR], fmt='o', color='#b2182b', capsize=3)
    ax.axvline(1, ls='--', c='grey')
    ax.set_yticks(ypos, ['%s (case=%d)' % (r['label'], r['cases']) for r in res], fontsize=9)
    ax.set_xlabel('Adjusted OR (95% CI) for thyroid cancer')
    ax.set_xscale('log')
    ax.set_title('NHANES 2005-2018: stress proxies vs thyroid cancer')
    plt.tight_layout()
    plt.savefig(os.path.join(BASE, 'figures', 'fig14_nhanes_forest.png'), dpi=150)
    plt.close()
print('DONE', flush=True)