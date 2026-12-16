#!/usr/bin/env python3
import os
import numpy as np

D = os.path.dirname(os.path.abspath(__file__))


def load(fn):
    t, rows = [], []
    is_ps = False
    for ln in open(os.path.join(D, fn)):
        if ln.startswith("@") and "xaxis" in ln and "ps" in ln:
            is_ps = True
        if ln.startswith(("@", "#")) or not ln.strip():
            continue
        p = ln.split()
        if len(p) < 2:
            continue
        t.append(float(p[0]))
        rows.append([float(x) for x in p[1:]])
    ncol = min(len(r) for r in rows)
    rows = [r[:ncol] for r in rows]
    t = np.array(t)
    if is_ps:
        t = t / 1000.0
    return t, np.array(rows)


def line(name, t, y, unit, scale=1.0):
    y = np.asarray(y) * scale
    half = len(y) // 2
    print(f"{name:24s} overall mean={y.mean():.3f} sd={y.std():.3f} "
          f"min={y.min():.3f} max={y.max():.3f} | late(>25ns) "
          f"mean={y[t >= 25].mean():.3f} sd={y[t >= 25].std():.3f} {unit}")


t, y = load("rmsd_backbone.xvg"); line("backbone RMSD", t, y[:, 0], "A", 10)
t, y = load("rmsd_ligand.xvg"); line("ligand RMSD", t, y[:, 0], "A", 10)
t, y = load("mindist.xvg"); line("min distance", t, y[:, 0], "nm")
t, y = load("sasa.xvg"); line("SASA", t, y[:, 0], "nm2")
t, y = load("gyrate.xvg"); line("Rg total", t, y[:, 0], "A", 10)

t, y = load("rmsf_ca.xvg")
y = y[:, 0] * 10
print(f"\nresidue RMSF: n={len(y)} mean={y.mean():.3f} max={y.max():.3f} A")
idx = np.argsort(y)[::-1][:8]
print("most fluctuating residues:",
      ", ".join(f"{int(t[i])}:{y[i]:.2f}" for i in idx))
print("residue range:", int(t[0]), "-", int(t[-1]))
