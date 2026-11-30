# -*- coding: utf-8 -*-
"""Compose Figure 1 panels B-E: 2x2 grid, explicit panel labels."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

FIG = r"D:\投稿\双热点基因\双热点基因\pilot分析\figures"
imgs = {k: mpimg.imread(f"{FIG}\\{v}") for k, v in [
    ("B", "fig1_m6A_vs_TDS_barplot.png"),
    ("C", "fig2_key_scatters.png"),
    ("D", "fig4_BRAF_strata.png"),
    ("E", "fig6_histology_gradient.png"),
]}
ar = {k: v.shape[0] / v.shape[1] for k, v in imgs.items()}

W = 12.0
cw = 5.55           # cell width
gapx = 0.45
gapy = 0.75
r1 = max(cw * ar["B"], cw * ar["C"])   # top row height
r2 = max(cw * ar["D"], cw * ar["E"])   # bottom row height
H = 0.55 + r1 + gapy + r2 + 0.15

fig = plt.figure(figsize=(W, H), dpi=200)
fig.patch.set_facecolor("white")

def place(key, x, ytop, w):
    img = imgs[key]
    h = w * ar[key]
    ax = fig.add_axes([x / W, (ytop - h) / H, w / W, h / H])
    ax.imshow(img); ax.axis("off")
    fig.text((x - 0.28) / W, (ytop + 0.10) / H, key, fontsize=16,
             fontweight="bold", color="#263238", va="bottom", ha="left")

ytop1 = H - 0.55
place("B", 0.35, ytop1, cw)
place("C", 0.35 + cw + gapx, ytop1, cw)
ytop2 = ytop1 - r1 - gapy
place("D", 0.35, ytop2, cw)
place("E", 0.35 + cw + gapx, ytop2, cw)

out = FIG + r"\fig1_composite.png"
plt.savefig(out, dpi=200, facecolor="white")
print("saved", out, f"({W}x{round(H,2)} in)")