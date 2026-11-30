# -*- coding: utf-8 -*-
"""Inspect GSE151179 series matrix structure and sample metadata."""
import gzip, re

P = r"D:\投稿\双热点基因\双热点基因\pilot分析\data\GSE151179_series_matrix.txt.gz"
meta = {}
with gzip.open(P, "rt", errors="ignore") as f:
    for line in f:
        line = line.rstrip("\n")
        if line.startswith("!Series_matrix_table_begin"):
            break
        if line.startswith("!Sample_"):
            key, _, rest = line.partition("\t")
            vals = [v.strip('"') for v in rest.split("\t")]
            meta.setdefault(key, []).append(vals)
        if line.startswith("!series_matrix_table_begin"):
            break

for k, v in meta.items():
    if k in ("!Sample_title", "!Sample_geo_accession", "!Sample_characteristics_ch1",
             "!Sample_source_name_ch1", "!Sample_relation"):
        uniq = {}
        for vals in v:
            for i, x in enumerate(vals):
                uniq.setdefault(i, x)
        print(k, "n_cols=", len(v[0]) if v else 0)
        items = list(uniq.items())
        for i, x in items[:8]:
            print("   ", i, x[:120])
        if len(items) > 8:
            print("    ...", len(items), "cols")
        print()