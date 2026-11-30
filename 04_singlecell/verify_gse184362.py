# -*- coding: utf-8 -*-
"""校验所有已下载文件的大小与 gzip 完整性，清除坏文件标记以便重下。"""
import os, gzip

OUT = r'D:\投稿\双热点基因\双热点基因\pilot分析\data\GSE184362'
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

bad = []
for base, sizes in EXPECT.items():
    for k, exp in zip(KINDS, sizes):
        fn = '%s_%s' % (base, k)
        dest = os.path.join(OUT, fn)
        ok = os.path.exists(dest) and os.path.getsize(dest) == exp
        if ok:
            try:
                with gzip.open(dest, 'rb') as f:
                    while f.read(1 << 22): pass
            except Exception:
                ok = False
        if not ok:
            bad.append(fn)
            sz = os.path.getsize(dest) if os.path.exists(dest) else 'NA'
            for p in (dest, dest + '.ok'):
                if os.path.exists(p): os.remove(p)
            print('BAD:', fn, 'size=%s expect=%d' % (sz, exp), flush=True)
print('损坏/缺失 %d 个文件' % len(bad), flush=True)