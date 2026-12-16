#!/usr/bin/env python3
import csv
import os
from collections import defaultdict

O = os.path.dirname(os.path.abspath(__file__))
path = os.path.join(O, "FINAL_DECOMP_MMPBSA.csv")

section = sub = cols = None
acc = defaultdict(lambda: defaultdict(list))

for raw in open(path):
    s = raw.strip()
    if s in ("Complex:", "Receptor:", "Ligand:", "DELTAS:"):
        section = s.rstrip(":")
        sub = None
        cols = None
        continue
    if "Total Decomposition Contribution" in s:
        sub = "TDC"; cols = None; continue
    if "Sidechain Decomposition Contribution" in s:
        sub = "SDC"; continue
    if "Backbone Decomposition Contribution" in s:
        sub = "BDC"; continue
    if section != "DELTAS" or sub != "TDC" or not s:
        continue
    row = next(csv.reader([s]))
    if row[0] == "Frame #":
        cols = row
        continue
    if cols is None:
        continue
    res = row[1]
    vals = dict(zip(cols[2:], map(float, row[2:])))
    for k, v in vals.items():
        acc[res][k].append(v)

summary = []
for res, d in acc.items():
    means = {k: sum(v) / len(v) for k, v in d.items()}
    means["n"] = len(d["TOTAL"])
    summary.append((res, means))

summary.sort(key=lambda x: x[1]["TOTAL"])

print("residues:", len(summary), "frames per residue:", summary[0][1]["n"])
print("\nTop 15 favorable residues (kcal/mol)")
print("%-14s %8s %8s %8s %8s %8s" %
      ("Residue", "vdW", "Electro", "Polar", "NonPol", "TOTAL"))
for res, m in summary[:15]:
    tag = res.replace("R::", "").replace(":", "")
    print("%-14s %8.2f %8.2f %8.2f %8.2f %8.2f" % (
        tag, m["van der Waals"], m["Electrostatic"],
        m["Polar Solvation"], m["Non-Polar Solv."], m["TOTAL"]))

print("\nUnfavorable residues (TOTAL > 0.5)")
for res, m in summary:
    if m["TOTAL"] > 0.5:
        print("%-14s TOTAL %6.2f" %
              (res.replace("R::", "").replace(":", ""), m["TOTAL"]))

print("\nSum of residue TOTAL: %.2f (within-6 residues only)" %
      sum(m["TOTAL"] for _, m in summary))
