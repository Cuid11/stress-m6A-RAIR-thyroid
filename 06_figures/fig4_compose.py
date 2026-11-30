# -*- coding: utf-8 -*-
"""Compose Figure 4: A-B (UMAP atlas) / C (thyrocyte tissue gradient) / D-E (phenotype mapping)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

FIG = r"D:\投稿\双热点基因\双热点基因\pilot分析\figures"
imgs = {k: mpimg.imread(f"{FIG}\\{v}") for k, v in [
    ("AB", "fig10_sc_umap.png"),
    ("C", "fig11_sc_thyrocyte.png"),
    ("DE", "fig13_phenotype_mapping.png"),
]}
ar = {k: v.shape[0] / v.shape[1] for k, v in imgs.items()}

W = 12.0
wAB = 7.2
wWide = 11.3
hAB = wAB * ar["AB"]
hC = wWide * ar["C"]
hDE = wWide * ar["DE"]
gapy = 0.65
H = 0.55 + hAB + gapy + hC + gapy + hDE + 0.2

fig = plt.figure(figsize=(W, H), dpi=200)
fig.patch.set_facecolor("white")

def place(key, img, label, x, ytop, w):
    h = w * ar[key]
    ax = fig.add_axes([x / W, (ytop - h) / H, w / W, h / H])
    ax.imshow(img); ax.axis("off")
    fig.text((x - 0.02) / W, (ytop + 0.10) / H, label, fontsize=15,
             fontweight="bold", color="#263238", va="bottom", ha="left")

ytop = H - 0.55
place("AB", imgs["AB"], "A–B", (W - wAB) / 2, ytop, wAB)
ytop -= hAB + gapy
place("C", imgs["C"], "C", (W - wWide) / 2, ytop, wWide)
ytop -= hC + gapy
place("DE", imgs["DE"], "D–E", (W - wWide) / 2, ytop, wWide)

out = FIG + r"\fig4_composite.png"
plt.savefig(out, dpi=200, facecolor="white")
print("saved", out, f"({W}x{round(H,2)} in)")