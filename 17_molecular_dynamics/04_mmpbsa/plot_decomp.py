#!/usr/bin/env python3
import csv
import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11, "axes.linewidth": 1.0,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

O = os.path.dirname(os.path.abspath(__file__))
path = os.path.join(O, "FINAL_DECOMP_MMPBSA.csv")

section = sub = cols = None
acc = defaultdict(lambda: defaultdict(list))
for raw in open(path):
    s = raw.strip()
    if s in ("Complex:", "Receptor:", "Ligand:", "DELTAS:"):
        section = s.rstrip(":"); sub = None; continue
    if "Total Decomposition" in s: sub = "TDC"; continue
    if "Sidechain Decomposition" in s: sub = "SDC"; continue
    if "Backbone Decomposition" in s: sub = "BDC"; continue
    if section != "DELTAS" or sub != "TDC" or not s: continue
    row = next(csv.reader([s]))
    if row[0] == "Frame #": cols = row; continue
    if row[1].startswith("L::"):
        continue
    for k, v in zip(cols[2:], map(float, row[2:])):
        acc[row[1]][k].append(v)

rows = []
for res, d in acc.items():
    m = {k: sum(v) / len(v) for k, v in d.items()}
    tag = res.replace("R::", "").replace(":", "")
    rows.append((tag, m))
rows.sort(key=lambda x: x[1]["TOTAL"])

labels = [r[0] for r in rows]
comps = [("van der Waals", "#2c6fbb"), ("Electrostatic", "#d65f5f"),
         ("Polar Solvation", "#eea243"), ("Non-Polar Solv.", "#59a14f")]

y = np.arange(len(rows))
fig, ax = plt.subplots(figsize=(10.5, 9.5))
neg_bottom = np.zeros(len(rows))
pos_bottom = np.zeros(len(rows))
for name, color in comps:
    vals = np.array([m[name] for _, m in rows])
    neg = np.minimum(vals, 0.0)
    pos = np.maximum(vals, 0.0)
    ax.barh(y, neg, left=neg_bottom, color=color, edgecolor="white",
            height=0.72, label=name)
    ax.barh(y, pos, left=pos_bottom, color=color, edgecolor="white",
            height=0.72)
    neg_bottom += neg
    pos_bottom += pos
tot = np.array([m["TOTAL"] for _, m in rows])
ax.plot(tot, y, "k_", markersize=12, markeredgewidth=1.5, label="Net total")

ax.set_yticks(y)
ax.set_yticklabels(labels)
ax.invert_yaxis()
ax.axvline(0, color="black", lw=0.8)
ax.set_xlabel("Binding Energy Contribution (kcal/mol)")
ax.set_title("Per-Residue Binding Free Energy Decomposition (CES1-BPDE)")
ax.legend(loc="upper right", frameon=True, fontsize=10)
ax.grid(axis="x", lw=0.4, alpha=0.5)
fig.tight_layout()
fig.savefig(os.path.join(O, "residue_energy_decomp.pdf"), bbox_inches="tight")
fig.savefig(os.path.join(O, "residue_energy_decomp.png"), dpi=200,
            bbox_inches="tight")
