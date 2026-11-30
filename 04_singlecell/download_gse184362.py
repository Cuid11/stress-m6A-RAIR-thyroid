# -*- coding: utf-8 -*-
"""GSE184362 下载器 v3：单线程、官方大小校验、gzip 完整性检查、断点续传。"""
import urllib.request, ssl, os, time, gzip, json

BASE = 'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5585nnn/{gsm}/suppl/'
OUT = r'D:\投稿\双热点基因\双热点基因\pilot分析\data\GSE184362'
os.makedirs(OUT, exist_ok=True)
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE

# 官方 filelist.txt 的期望大小
EXPECT = {
 'GSM5585102_PTC1_T': (24165, 264505, 27436423), 'GSM5585103_PTC1_P': (35505, 264505, 24461613),
 'GSM5585104_PTC2_T': (21228, 264505, 15722672), 'GSM5585105_PTC2_P': (30817, 264505, 30192739),
 'GSM5585106_PTC2_LeftLN': (40838, 264505, 35573597), 'GSM5585107_PTC3_T': (36999, 318733, 24931432),
 'GSM5585108_PTC3_P': (47357, 318733, 28911923), 'GSM5585109_PTC3_LeftLN': (52872, 318733, 30556843),
 'GSM5585110_PTC3_RightLN': (56273, 318733, 30974566), 'GSM5585111_PTC4_SC': (16482, 318733, 18383205),
 'GSM5585112_PTC5_T': (23054, 318733, 22143226), 'GSM5585113_PTC5_P': (14677, 318733, 15059005),
 'GSM5585114_PTC5_RightLN': (31575, 318733, 40718996), 'GSM5585115_PTC6_RightLN': (32876, 318733, 29290258),
 'GSM5585116_PTC7_RightLN': (45159, 318733, 52749264), 'GSM5585117_PTC8_T': (53454, 318733, 65104046),
 'GSM5585118_PTC8_P': (71703, 318733, 73566946), 'GSM5585119_PTC9_T': (51335, 318733, 74488865),
 'GSM5585120_PTC9_P': (37206, 318733, 43202230), 'GSM5585121_PTC10_T': (107898, 318733, 74306791),
 'GSM5585122_PTC10_RightLN': (46600, 318733, 82357730), 'GSM5585123_PTC11_RightLN': (37211, 318733, 55712183),
 'GSM5585124_PTC11_SC': (37004, 318733, 66836513),
}
KINDS = ['barcodes.tsv.gz', 'features.tsv.gz', 'matrix.mtx.gz']

def gz_ok(path):
    try:
        with gzip.open(path, 'rb') as f:
            while f.read(1 << 20): pass
        return True
    except Exception:
        return False

def fetch(url, dest, expected, tries=20):
    for t in range(tries):
        try:
            pos = os.path.getsize(dest) if os.path.exists(dest) else 0
            if pos >= expected:
                if pos == expected and gz_ok(dest):
                    return expected
                os.remove(dest); pos = 0  # 大小异常或损坏，重来
            req = urllib.request.Request(url)
            req.add_header('Range', 'bytes=%d-' % pos)
            with urllib.request.urlopen(req, context=ctx, timeout=600) as r:
                code = getattr(r, 'status', 200)
                if code == 200 and pos > 0:
                    # 服务器不支持断点，覆盖了——重开文件
                    f = open(dest, 'wb')
                else:
                    f = open(dest, 'ab')
                with f:
                    while True:
                        chunk = r.read(1 << 20)
                        if not chunk: break
                        f.write(chunk)
            if os.path.getsize(dest) == expected and gz_ok(dest):
                return expected
            print('  不完整 %d/%d，继续续传' % (os.path.getsize(dest), expected), flush=True)
        except Exception as e:
            wait = min(120, 15 * (t + 1))
            print('  retry %d %s: %s (sleep %ds)' % (t, os.path.basename(dest), str(e)[:80], wait), flush=True)
            time.sleep(wait)
    return None

todo = []
# 优先下载核心样本：RAIR 转移灶(SC) > 癌旁(P) > 原发(T) > 淋巴结(LN)
PRIORITY = ['GSM5585111_PTC4_SC', 'GSM5585124_PTC11_SC',
            'GSM5585103_PTC1_P', 'GSM5585108_PTC3_P', 'GSM5585113_PTC5_P', 'GSM5585118_PTC8_P', 'GSM5585120_PTC9_P',
            'GSM5585102_PTC1_T', 'GSM5585107_PTC3_T', 'GSM5585112_PTC5_T', 'GSM5585117_PTC8_T', 'GSM5585119_PTC9_T', 'GSM5585121_PTC10_T',
            'GSM5585104_PTC2_T', 'GSM5585105_PTC2_P', 'GSM5585106_PTC2_LeftLN', 'GSM5585109_PTC3_LeftLN',
            'GSM5585110_PTC3_RightLN', 'GSM5585114_PTC5_RightLN', 'GSM5585115_PTC6_RightLN', 'GSM5585116_PTC7_RightLN',
            'GSM5585122_PTC10_RightLN', 'GSM5585123_PTC11_RightLN']
for base in PRIORITY:
    sizes = EXPECT[base]
    gsm = base.split('_')[0]
    for k, exp in zip(KINDS, sizes):
        fn = '%s_%s' % (base, k)
        dest = os.path.join(OUT, fn)
        if os.path.exists(dest + '.ok'):
            continue
        if os.path.exists(dest) and os.path.getsize(dest) == exp and gz_ok(dest):
            open(dest + '.ok', 'w').write(str(exp)); continue
        todo.append((BASE.format(gsm=gsm) + fn, dest, exp))

print('待下载 %d 个文件' % len(todo), flush=True)
failed = []
for i, (url, dest, exp) in enumerate(todo, 1):
    r = fetch(url, dest, exp)
    if r is None:
        failed.append(dest)
        print('[%d/%d] FAILED %s' % (i, len(todo), os.path.basename(dest)), flush=True)
    else:
        open(dest + '.ok', 'w').write(str(r))
        print('[%d/%d] %s  %.1f MB' % (i, len(todo), os.path.basename(dest), r / 1e6), flush=True)

print('ALL DONE, failed=%d' % len(failed), flush=True)
for f in failed: print('  STILL FAILED:', f, flush=True)