#!/usr/bin/env python3
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 12, "axes.linewidth": 1.0,
    "xtick.direction": "out", "ytick.direction": "out",
    "axes.labelsize": 13, "axes.titlesize": 14,
    "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42,
})

BLUE, ORANGE, GREY, GREEN, RED = "#4C72B0", "#D95F02", "#7F7F7F", "#59A14F", "#C44E52"
A = os.path.dirname(os.path.abspath(__file__))


def load(fn, col=1, norm_time=True):
    t, y = [], []
    for ln in open(os.path.join(A, fn)):
        if ln[0] in "@#" or not ln.strip():
            continue
        p = ln.split()
        t.append(float(p[0]))
        y.append(float(p[col]))
    t = np.array(t)
    if norm_time and t.max() > 100:
        t = t / 1000.0
    return t, np.array(y)


t_bb, bb = load("rmsd_backbone.xvg")
t_lig, lig = load("rmsd_ligand.xvg")
resf, rmsf = load("rmsf_ca.xvg", norm_time=False)
t_rg, rg = load("gyrate.xvg", col=1)
t_sa, sasa = load("sasa.xvg")
t_md, mdist = load("mindist.xvg")
t_hb, hb = load("hbnum_per_frame.xvg")

fig = plt.figure(figsize=(18, 10.5))
gs = fig.add_gridspec(2, 3, left=0.06, right=0.97, top=0.93,
                      bottom=0.08, wspace=0.27, hspace=0.32)

ax = fig.add_subplot(gs[0, 0])
ax.plot(t_bb, bb * 10, color=BLUE, lw=1.4)
late = bb[t_bb > 25] * 10
ax.axhline(late.mean(), color=ORANGE, ls="--", lw=1.0)
ax.set_xlim(0, 50); ax.set_xlabel("Time (ns)"); ax.set_ylabel("RMSD (A)")
ax.set_title("(A) Protein Backbone RMSD")
ax.text(0.03, 0.95, "post-25 ns: %.2f +/- %.2f A" % (late.mean(), late.std()),
        transform=ax.transAxes, va="top", fontsize=11, color=GREY)

ax = fig.add_subplot(gs[0, 1])
ax.plot(t_lig, lig * 10, color=GREEN, lw=1.4)
late = lig[t_lig > 25] * 10
ax.axhline(late.mean(), color=ORANGE, ls="--", lw=1.0)
ax.set_xlim(0, 50); ax.set_xlabel("Time (ns)"); ax.set_ylabel("RMSD (A)")
ax.set_title("(B) BPDE Ligand RMSD")
ax.text(0.03, 0.95, "post-25 ns: %.2f +/- %.2f A\npeak %.2f A" %
        (late.mean(), late.std(), lig.max() * 10),
        transform=ax.transAxes, va="top", fontsize=11, color=GREY)

ax = fig.add_subplot(gs[0, 2])
ax.plot(resf, rmsf * 10, color=BLUE, lw=1.0)
ax.axhline(rmsf.mean() * 10, color=ORANGE, ls="--", lw=1.0)
ax.set_xlabel("Residue number"); ax.set_ylabel("RMSF (A)")
ax.set_title("(C) Per-Residue RMSF (n = %d)" % len(resf))
ax.annotate("disordered loop 337-371\n(residue 362 missing)",
            xy=(362, rmsf.max() * 10), xytext=(380, 2.0),
            fontsize=10, color=RED,
            arrowprops=dict(arrowstyle="->", color=RED, lw=0.8))
ax.text(0.03, 0.95, "mean %.2f A" % (rmsf.mean() * 10),
        transform=ax.transAxes, va="top", fontsize=11, color=GREY)

ax = fig.add_subplot(gs[1, 0])
ax.plot(t_rg, rg * 10, color=BLUE, lw=1.4)
ax.set_xlim(0, 50); ax.set_xlabel("Time (ns)"); ax.set_ylabel("RMSD (A)")
ax.set_title("(D) Radius of Gyration")
ax.text(0.03, 0.95, "%.2f +/- %.2f A" % (rg.mean() * 10, rg.std() * 10),
        transform=ax.transAxes, va="top", fontsize=11, color=GREY)

ax = fig.add_subplot(gs[1, 1])
ax.plot(t_sa, sasa, color=GREEN, lw=1.4)
ax.set_xlim(0, 50); ax.set_xlabel("Time (ns)"); ax.set_ylabel("SASA (nm2)")
ax.set_title("(E) Solvent Accessible Surface Area")
ax.text(0.03, 0.95, "%.1f +/- %.1f nm2" % (sasa.mean(), sasa.std()),
        transform=ax.transAxes, va="top", fontsize=11, color=GREY)

ax = fig.add_subplot(gs[1, 2])
ax.fill_between(t_hb, hb, step="mid", color=BLUE, alpha=0.25)
ax.plot(t_hb, hb, color=BLUE, lw=1.2, label="H-bond count")
ax.set_xlim(0, 50); ax.set_xlabel("Time (ns)")
ax.set_ylabel("H-bond number", color=BLUE)
ax.tick_params(axis="y", labelcolor=BLUE)
ax.set_ylim(0, 5)
ax2 = ax.twinx()
ax2.plot(t_md, mdist, color=ORANGE, lw=1.3, label="Min distance")
ax2.set_ylabel("Min distance (nm)", color=ORANGE)
ax2.tick_params(axis="y", labelcolor=ORANGE)
ax2.set_ylim(0, 0.5)
ax.set_title("(F) H-Bonds & Ligand-Protein Distance")
ax.text(0.03, 0.95, "mean %.2f H-bonds/frame" % hb.mean(),
        transform=ax.transAxes, va="top", fontsize=11, color=GREY)

fig.suptitle("CES1-BPDE 50 ns Molecular Dynamics Quality Assessment",
             fontsize=16, y=0.985)
fig.savefig(os.path.join(A, "MD_quality_multipanel.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(A, "MD_quality_multipanel.png"), dpi=180,
            bbox_inches="tight")
