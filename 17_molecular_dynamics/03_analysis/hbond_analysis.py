#!/usr/bin/env python3
import os
import collections
import numpy as np

D = os.path.dirname(os.path.abspath(__file__))
F = os.path.join(D, "hb_frames.pdb")
DCUT, ACUT = 0.35, np.radians(150.0)

meta, frames, cur = [], [], None
with open(F) as fh:
    for ln in fh:
        if ln.startswith("MODEL"):
            cur = []
        elif ln.startswith("ENDMDL"):
            frames.append(cur)
            cur = None
        elif ln.startswith(("ATOM", "HETATM")):
            name = ln[12:16].strip()
            resn = ln[17:20].strip()
            resi = int(ln[22:26])
            xyz = [float(ln[30:38]) / 10.0, float(ln[38:46]) / 10.0,
                   float(ln[46:54]) / 10.0]
            if len(frames) == 0:
                meta.append((name, resn, resi))
            if cur is not None:
                cur.append(xyz)
X = np.array(frames)
nframe, natom = X.shape[0], X.shape[1]
names = [m[0] for m in meta]
resns = [m[1] for m in meta]
resis = [m[2] for m in meta]
is_lig = np.array([r == "UNL" for r in resns])
is_na = np.array([r == "NA" for r in resns])
lig_local = {i: k + 1 for k, i in enumerate(np.where(is_lig)[0])}
local_to_g = {v: k for k, v in lig_local.items()}

lig_don = [(local_to_g[24], local_to_g[1]),
           (local_to_g[37], local_to_g[23])]
lig_acc = [local_to_g[1], local_to_g[4], local_to_g[23]]

prot_rec_acc = [i for i in range(natom) if not is_lig[i] and not is_na[i]
                and names[i][0] == "O"]

prot_don = []
heavy = [i for i in range(natom) if not is_lig[i] and not is_na[i]
         and names[i][0] in ("N", "O")]
for hi in range(natom):
    if is_lig[hi] or is_na[hi] or names[hi][0] != "H":
        continue
    cand = [i for i in heavy if resis[i] == resis[hi] and resns[i] == resns[hi]]
    if not cand:
        continue
    d0 = np.linalg.norm(X[0, cand] - X[0, hi], axis=1)
    di = cand[int(np.argmin(d0))]
    if d0.min() < 0.12:
        prot_don.append((hi, di))


def angle(v1, v2):
    c = np.sum(v1 * v2, axis=-1) / (
        np.linalg.norm(v1, axis=-1) * np.linalg.norm(v2, axis=-1) + 1e-9)
    return np.arccos(np.clip(c, -1, 1))


events = collections.Counter()
event_dist = collections.defaultdict(list)
event_ang = collections.defaultdict(list)
n_per_frame = np.zeros(nframe, int)

for fi in range(nframe):
    x = X[fi]
    found = {}
    for hg, dg in lig_don:
        H, D = x[hg], x[dg]
        A = x[prot_rec_acc]
        dHA = np.linalg.norm(A - H, axis=1)
        dDA = np.linalg.norm(A - D, axis=1)
        ang = angle(D - H, A - H)
        for k in np.where((dHA < DCUT) & (dDA < DCUT) & (ang > ACUT))[0]:
            ai = prot_rec_acc[k]
            key = f"BPDE {names[hg]} (donor) -> {resns[ai]}{resis[ai]} {names[ai]}"
            found[key] = (float(dHA[k]), float(ang[k]))
    for hg, dg in prot_don:
        H, D = x[hg], x[dg]
        A = x[lig_acc]
        dHA = np.linalg.norm(A - H, axis=1)
        dDA = np.linalg.norm(A - D, axis=1)
        ang = angle(D - H, A - H)
        for k in np.where((dHA < DCUT) & (dDA < DCUT) & (ang > ACUT))[0]:
            ag = lig_acc[k]
            key = f"{resns[hg]}{resis[hg]} {names[hg]} (donor) -> BPDE {names[ag]}"
            found[key] = (float(dHA[k]), float(ang[k]))
    for key, (dd, aa) in found.items():
        events[key] += 1
        event_dist[key].append(dd)
        event_ang[key].append(aa)
    n_per_frame[fi] = len(found)

print(f"hbond types={len(events)} frames={nframe}")
print(f"{'hbond':42s}{'frames':>7}{'occ%':>8}{'dist':>8}{'angle':>8}")
for key, cnt in sorted(events.items(), key=lambda kv: -kv[1]):
    print(f"{key:42s}{cnt:>7}{cnt/nframe*100:>8.1f}"
          f"{np.mean(event_dist[key]):>8.3f}"
          f"{np.degrees(np.mean(event_ang[key])):>8.1f}")

with open(os.path.join(D, "hbonds.tsv"), "w") as fh:
    fh.write("hbond\tframes\toccupancy_pct\tmean_dist_nm\tmean_angle_deg\n")
    for key, cnt in sorted(events.items(), key=lambda kv: -kv[1]):
        fh.write(f"{key}\t{cnt}\t{cnt/nframe*100:.1f}\t"
                 f"{np.mean(event_dist[key]):.3f}\t"
                 f"{np.degrees(np.mean(event_ang[key])):>8.1f}\n")

with open(os.path.join(D, "hbnum_per_frame.xvg"), "w") as fh:
    fh.write("@title H-bond count per frame\n@xaxis Time (ns)\n@yaxis Number\n")
    for fi in range(nframe):
        fh.write(f"{fi*0.1:.1f}\t{n_per_frame[fi]}\n")
