#!/usr/bin/env python3
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter
from scipy.interpolate import griddata

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 13, "axes.linewidth": 1.1,
    "axes.labelsize": 15, "axes.titlesize": 16,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

HERE = os.path.dirname(os.path.abspath(__file__))

blocks, cur = [], []
for ln in open(os.path.join(HERE, "proj.xvg")):
    if ln.startswith("&"):
        if cur:
            blocks.append(cur)
            cur = []
    elif ln[0] not in "#@":
        cur.append([float(x) for x in ln.split()])
if cur:
    blocks.append(cur)
pc1 = np.array(blocks[0])[:, 1]
pc2 = np.array(blocks[1])[:, 1]
assert len(pc1) == len(pc2)

ev = []
for ln in open(os.path.join(HERE, "eigenval.xvg")):
    if ln[0] not in "#@":
        ev.append(float(ln.split()[1]))
ev = np.array(ev)

KBT = 8.314462618 * 300.0 / 1000.0
NB = 90
CAP = 12.0

H, xe, ye = np.histogram2d(pc1, pc2, bins=NB)
Hs = gaussian_filter(H.astype(float), sigma=1.3)
xc = (xe[:-1] + xe[1]) / 2.0
yc = (ye[:-1] + ye[1]) / 2.0
X, Y = np.meshgrid(xc, yc, indexing="ij")
mask = Hs > 0
Hmax = Hs[mask].max()
G = np.full_like(Hs, np.nan)
G[mask] = -KBT * np.log(Hs[mask] / Hmax)
Gfill = np.where(np.isnan(G), CAP, np.clip(G, 0, CAP))

imin = np.unravel_index(np.nanargmin(G), G.shape)
c1c, c2c = xc[imin[0]], yc[imin[1]]
frame = int(np.argmin((pc1 - c1c) ** 2 + (pc2 - c2c) ** 2))

fig, ax = plt.subplots(figsize=(9.2, 7.0))
levels = np.linspace(0, CAP, 22)
cf = ax.contourf(X, Y, Gfill, levels=levels, cmap="jet", extend="neither")
ax.contour(X, Y, Gfill, levels=levels[::3], colors="k",
           linewidths=0.5, alpha=0.45)
ax.set_xlabel("PC1 (nm)"); ax.set_ylabel("PC2 (nm)")
ax.set_title("Gibbs Free Energy Landscape (CES1 C-alpha)")
cb = fig.colorbar(cf, ax=ax, pad=0.02)
cb.set_label("Gibbs Free Energy (kJ/mol)")
ax.scatter([c1c], [c2c], marker="x", s=70, color="white", linewidths=2.0)
ax.annotate("global minimum", xy=(c1c, c2c),
            xytext=(c1c - 1.75, c2c + 0.55), fontsize=12, color="white",
            arrowprops=dict(arrowstyle="->", color="white", lw=1.0))
fig.savefig(os.path.join(HERE, "FEL_2D_contour.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(HERE, "FEL_2D_preview.png"), dpi=150,
            bbox_inches="tight")
plt.close(fig)

px = np.linspace(xc.min(), xc.max(), 120)
py = np.linspace(yc.min(), yc.max(), 120)
Xi, Yi = np.meshgrid(px, py)
pts = np.column_stack([X.ravel(), Y.ravel()])
Zi = griddata(pts, Gfill.ravel(), (Xi, Yi), method="cubic")
Zi = np.clip(np.where(np.isnan(Zi), CAP, Zi), 0, CAP)

fig3 = plt.figure(figsize=(11.5, 8.6))
ax3 = fig3.add_subplot(111, projection="3d")
surf = ax3.plot_surface(Xi, Yi, Zi, cmap="jet", linewidth=0,
                        antialiased=True, rstride=1, cstride=1, alpha=0.95)
ax3.set_xlabel("PC1 (nm)", labelpad=12)
ax3.set_ylabel("PC2 (nm)", labelpad=12)
ax3.set_zlabel("Gibbs Free Energy (kJ/mol)", labelpad=12)
ax3.set_title("Gibbs Free Energy Landscape (3D Surface)")
ax3.view_init(elev=28, azim=-58)
ax3.set_zlim(0, CAP)
cb3 = fig3.colorbar(surf, shrink=0.62, aspect=14, pad=0.08)
cb3.set_label("Gibbs Free Energy (kJ/mol)")
fig3.savefig(os.path.join(HERE, "FEL_3D_surface.pdf"), bbox_inches="tight")
fig3.savefig(os.path.join(HERE, "FEL_3D_preview.png"), dpi=150,
             bbox_inches="tight")
plt.close(fig3)

with open(os.path.join(HERE, "fel_minframe.txt"), "w") as fh:
    fh.write("%d\n%d\n%.4f\n%.4f\n" % (frame, frame * 10, c1c, c2c))
