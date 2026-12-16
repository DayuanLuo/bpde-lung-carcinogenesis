#!/usr/bin/env python3
import os

O = os.path.dirname(os.path.abspath(__file__))
NPROT, NLIG = 8268, 37

frames, cur = [], None
for ln in open(os.path.join(O, "com_traj.pdb")):
    if ln.startswith("MODEL"):
        cur = []
    elif ln.startswith("ENDMDL"):
        frames.append(cur)
        cur = None
    elif ln.startswith(("ATOM", "HETATM")):
        cur.append(ln.rstrip("\n"))
assert cur is None
for fr in frames:
    assert len(fr) == NPROT + NLIG, len(fr)


def write_multi(path, atom_subset):
    with open(path, "w") as fh:
        for fi, fr in enumerate(frames):
            fh.write("MODEL     %4d\n" % (fi + 1))
            for ln in atom_subset(fr):
                fh.write(ln + "\n")
            fh.write("ENDMDL\n")
        fh.write("END\n")


def write_ref(path, atom_subset):
    with open(path, "w") as fh:
        for ln in atom_subset(frames[0]):
            fh.write(ln + "\n")
        fh.write("END\n")


rec_sub = lambda fr: fr[:NPROT]
lig_sub = lambda fr: fr[NPROT:]
com_sub = lambda fr: fr

write_multi(os.path.join(O, "rec_traj.pdb"), rec_sub)
write_multi(os.path.join(O, "lig_traj.pdb"), lig_sub)
write_ref(os.path.join(O, "com.pdb"), com_sub)
write_ref(os.path.join(O, "rec.pdb"), rec_sub)
write_ref(os.path.join(O, "lig.pdb"), lig_sub)
