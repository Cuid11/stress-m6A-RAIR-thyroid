# proteomics_reader_direction.py
# Extract m6A-regulator protein directions from the independent 118-case FFPE
# proteomic cohort (Gui et al., Mol Cell Proteomics 2026;25(3):101513; PXD068266).
#
# Input: the journal's Supplementary Table mmc2.xlsx (six pairwise DEP sheets:
# ATC-vs-N, ATC-vs-PDTC, ATC-vs-PTC, PDTC-vs-N, PDTC-vs-PTC, PTC-vs-N),
# downloaded from the article page. Place it at data/proteomics/mmc2.xlsx.
# Note: sheets contain DEPs only, so absence of a protein means "not differential
# in that comparison" (or not quantified), NOT "not expressed".
#
# Output: per-sheet log2FC / p / q / Regulation for 25 m6A regulators, NIS
# (SLC5A5) and differentiation anchors (PAX8, TG, TPO, NKX2-1, TSHR).

import pandas as pd

PATH = "data/proteomics/mmc2.xlsx"
REGS = ["FTO", "ALKBH5", "METTL3", "METTL14", "METTL16", "WTAP", "VIRMA",
        "KIAA1429", "RBM15", "RBM15B", "ZC3H13", "HAKAI",
        "IGF2BP1", "IGF2BP2", "IGF2BP3", "YTHDF1", "YTHDF2", "YTHDF3",
        "YTHDC1", "YTHDC2", "HNRNPA2B1", "HNRNPC",
        "SLC5A5", "PAX8", "TG", "TPO", "NKX2-1", "TSHR"]

xl = pd.ExcelFile(PATH)
rows = []
for sheet in xl.sheet_names:
    df = pd.read_excel(xl, sheet_name=sheet)
    hits = df[df["Gene Name"].astype(str).str.upper().isin({r.upper() for r in REGS})]
    for _, r in hits.iterrows():
        rows.append({
            "comparison": sheet,
            "gene": r["Gene Name"],
            "log2FC": r["log2FoldChange"],
            "p": r["p-value"],
            "q": r["q-value"],
            "regulation": r["Regulation"],
        })

out = pd.DataFrame(rows).sort_values(["gene", "comparison"])
out.to_csv("data/proteomics/regulator_directions.csv", index=False)
print(out.to_string(index=False))
