# -*- coding: utf-8 -*-
"""下载并合并 NHANES 2005-2018 七周期：DEMO/MCQ/DPQ/SLQ/BMX，输出分析用宽表。"""
import urllib.request, ssl, io, os, time
import pandas as pd
import numpy as np
import pyreadstat

OUT = r'D:\投稿\双热点基因\双热点基因\pilot分析\data\NHANES'
os.makedirs(OUT, exist_ok=True)
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE

CYCLES = [(2005, 'D'), (2007, 'E'), (2009, 'F'), (2011, 'G'), (2013, 'H'), (2015, 'I'), (2017, 'J')]
FILES = ['DEMO', 'MCQ', 'DPQ', 'SLQ', 'BMX']

def fetch(year, name):
    path = os.path.join(OUT, '%s_%d.XPT' % (name, year))
    if os.path.exists(path) and os.path.getsize(path) > 10000:
        return path
    u = 'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%d/DataFiles/%s.XPT' % (year, name)
    for t in range(5):
        try:
            b = urllib.request.urlopen(u, context=ctx, timeout=180).read()
            if not b.startswith(b'HEADER RECORD'):
                raise ValueError('not xpt')
            open(path, 'wb').write(b)
            print('  %s_%d  %.1f MB' % (name, year, len(b) / 1e6), flush=True)
            return path
        except Exception as e:
            print('  retry %s_%d: %s' % (name, year, str(e)[:60]), flush=True)
            time.sleep(10 * (t + 1))
    return None

frames = []
for year, suf in CYCLES:
    parts = {}
    ok = True
    for f in FILES:
        fn = '%s_%s' % (f, suf)
        p = fetch(year, fn)
        if p is None:
            print('跳过 %s_%s（不可得）' % (f, suf), flush=True)
            parts[f] = None
            continue
        parts[f], _ = pyreadstat.read_xport(p)  # pandas read_sas 会错位，必须用 pyreadstat
    demo = parts.get('DEMO')
    if demo is None:
        continue
    d = demo[['SEQN', 'RIAGENDR', 'RIDAGEYR', 'RIDRETH1', 'DMDEDUC2', 'WTMEC2YR', 'SDMVPSU', 'SDMVSTRA']].copy()
    d.columns = ['SEQN', 'sex', 'age', 'race', 'edu', 'wt', 'psu', 'strata']
    mcq = parts.get('MCQ')
    if mcq is not None:
        cols = ['SEQN'] + [c for c in ['MCQ220', 'MCQ230A', 'MCQ230B', 'MCQ230C', 'MCQ160M'] if c in mcq.columns]
        m = mcq[cols].copy()
        m['thy_ca'] = 0
        for c in ['MCQ230A', 'MCQ230B', 'MCQ230C']:
            if c in m.columns:
                m['thy_ca'] = np.where(m[c] == 37, 1, m['thy_ca'])
        m.loc[(m.get('MCQ220') == 2), 'thy_ca'] = 0  # 明确无癌
        m['thy_prob'] = np.where(m.get('MCQ160M') == 1, 1, np.where(m.get('MCQ160M') == 2, 0, np.nan))
        d = d.merge(m[['SEQN', 'thy_ca', 'thy_prob']], on='SEQN', how='left')
    dpq = parts.get('DPQ')
    if dpq is not None:
        items = [c for c in dpq.columns if c.startswith('DPQ0') and len(c) == 6]
        p = dpq[['SEQN'] + items].copy()
        p[items] = p[items].where(p[items].isin([0, 1, 2, 3]))
        p['phq9'] = p[items].sum(axis=1, min_count=9)
        d = d.merge(p[['SEQN', 'phq9']], on='SEQN', how='left')
    slq = parts.get('SLQ')
    if slq is not None:
        s = slq[['SEQN']].copy()
        # 睡眠时长：SLD012/SLD013 (2015+)，SLD010H (旧周期)
        for c in ['SLD012', 'SLD013', 'SLD010H']:
            if c in slq.columns:
                s['sleep_h'] = slq[c].where(slq[c] <= 14)
                break
        if 'SLQ050' in slq.columns:
            s['trouble_sleep'] = np.where(slq['SLQ050'] == 1, 1, np.where(slq['SLQ050'] == 2, 0, np.nan))
        if 'SLQ120' in slq.columns:  # 白天过度嗜睡频率 (2015+)
            s['sleepy_day'] = slq['SLQ120'].where(slq['SLQ120'] <= 4)
        d = d.merge(s, on='SEQN', how='left')
    bmx = parts.get('BMX')
    if bmx is not None and 'BMXBMI' in bmx.columns:
        d = d.merge(bmx[['SEQN', 'BMXBMI']].rename(columns={'BMXBMI': 'bmi'}), on='SEQN', how='left')
    d['cycle'] = year
    frames.append(d)
    print('%d 周期合并 n=%d, 甲状腺癌=%d' % (year, len(d), int(np.nansum(d.get('thy_ca', 0)))), flush=True)

df = pd.concat(frames, ignore_index=True)
df['wt7'] = df['wt'] / len(CYCLES)  # 七周期合并权重
df['depress'] = np.where(df['phq9'] >= 10, 1, np.where(df['phq9'].notna(), 0, np.nan))
df['short_sleep'] = np.where(df['sleep_h'] < 7, 1, np.where(df['sleep_h'].notna(), 0, np.nan))
df.to_csv(os.path.join(OUT, 'nhanes_merged.csv'), index=False)
print('总计 n=%d, 甲状腺癌=%d, PHQ9>=10=%d' % (len(df), int(np.nansum(df.thy_ca)), int(np.nansum(df.depress))), flush=True)
print('DONE', flush=True)