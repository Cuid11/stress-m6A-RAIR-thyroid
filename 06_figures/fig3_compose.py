# -*- coding: utf-8 -*-
"""Compose Figure 3 panels A-C: A full-width top; B left, C right below."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

FIG = r"D:\投稿\双热点基因\双热点基因\pilot分析\figures"
imgs = {k: mpimg.imread(f"{FIG}\\{v}") for k, v in [
    ("A", "fig5_GSE151179_groups.png"),
    ("B", "fig9_signature_GEO_validation.png"),
    ("C", "fig7_GSE151179_scatters.png"),
]}
ar = {k: v.shape[0] / v.shape[1] for k, v in imgs.items()}

W = 12.0
wA = 11.2
hA = wA * ar["A"]
wB, wC = 4.7, 6.2
hB, hC = wB * ar["B"], wC * ar["C"]
row2 = max(hB, hC)
gapy = 0.7
H = 0.5 + hA + gapy + row2 + 0.2

fig = plt.figure(figsize=(W, H), dpi=200)
fig.patch.set_facecolor("white")

def place(key, x, ytop, w):
    img = imgs[key]
    h = w * ar[key]
    ax = fig.add_axes([x / W, (ytop - h) / H, w / W, h / H])
    ax.imshow(img); ax.axis("off")
    fig.text((x - 0.05) / W, (ytop + 0.08) / H, key, fontsize=16,
             fontweight="bold", color="#263238", va="bottom", ha="left")

ytop1 = H - 0.5
place("A", (W - wA) / 2, ytop1, wA)
ytop2 = ytop1 - hA - gapy
place("B", 0.45, ytop2, wB)
# C vertically centered against B
place("C", 5.6, ytop2 - (row2 - hC) / 2, wC)

out = FIG + r"\fig3_composite.png"
plt.savefig(out, dpi=200, facecolor="white")
print("saved", out, f"({W}x{round(H,2)} in)")