#!/usr/bin/env python3
import argparse
import os
import re
import shutil

SOLVENT_RESNAMES = {"SOL", "HOH", "WAT", "TIP3", "TIP4", "SPC", "NA", "CL", "K",
                    "MG", "CA", "ZN", "FE", "BR", "IOD", "CS", "RB", "LI", "F"}


def read_gro(path):
    lines = open(path).read().splitlines()
    if len(lines) < 3:
        raise SystemExit("invalid gro file: %s" % path)
    natoms = int(lines[1].strip())
    atoms = lines[2:2 + natoms]
    if len(atoms) != natoms:
        raise SystemExit("atom count mismatch in %s" % path)
    return lines[0], atoms, lines[2 + natoms]


def resname(atom_line):
    return atom_line[5:10].strip()


def renumber(atom_line, resnr, atomnr):
    return ("%5d" % resnr) + atom_line[5:15] + ("%5d" % atomnr) + atom_line[20:]


def box_vec(box_line):
    v = [float(x) for x in box_line.split()[:3]]
    while len(v) < 3:
        v.append(0.0)
    return v


def strip_solvent(atoms):
    kept = [a for a in atoms if resname(a) not in SOLVENT_RESNAMES]
    return kept, len(atoms) - len(kept)


def parse_molecules(topol_path):
    lines = open(topol_path).read().splitlines()
    entries, inmol = [], False
    for L in lines:
        s = L.strip()
        if s.startswith("["):
            inmol = s.lower().startswith("[ molecules ]")
            continue
        if not inmol or not s or s.startswith(";"):
            continue
        parts = s.split()
        if len(parts) >= 2 and parts[0].upper() not in SOLVENT_RESNAMES:
            try:
                entries.append((parts[0], int(parts[1])))
            except ValueError:
                pass
    return entries, lines


def moleculetype_name(itp_path):
    lines = open(itp_path, encoding="utf-8", errors="replace").read().splitlines()
    inmol = False
    for L in lines:
        s = L.strip()
        if s.startswith("["):
            inmol = s.lower().startswith("[ moleculetype ]")
            continue
        if not inmol or not s or s.startswith(";"):
            continue
        return s.split()[0]
    raise SystemExit("no [ moleculetype ] found in %s" % itp_path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--protein", required=True)
    ap.add_argument("--ligand", required=True)
    ap.add_argument("--topol", required=True)
    ap.add_argument("--lig-itp", required=True)
    ap.add_argument("--out-prefix", default="complex")
    ap.add_argument("--ff-dir", default=None)
    ap.add_argument("--keep-solvent", action="store_true")
    args = ap.parse_args()

    out_gro = args.out_prefix + ".gro"
    out_top = args.out_prefix + ".top"

    _, patoms, pbox = read_gro(args.protein)
    _, latoms, lbox = read_gro(args.ligand)
    if args.keep_solvent:
        prot, ndrop = patoms, 0
    else:
        prot, ndrop = strip_solvent(patoms)
    last_res = max(int(a[0:5]) for a in prot) if prot else 0
    last_atm = max(int(a[15:20]) for a in prot) if prot else 0
    latoms = [renumber(a, last_res + 1, last_atm + i + 1)
              for i, a in enumerate(latoms)]

    allatoms = prot + latoms
    pv, lv = box_vec(pbox), box_vec(lbox)
    merged = [max(pv[0], lv[0]), max(pv[1], lv[1]), max(pv[2], lv[2])]
    with open(out_gro, "w") as f:
        f.write("%s protein+ligand\n" % args.out_prefix)
        f.write("%5d\n" % len(allatoms))
        f.write("\n".join(allatoms) + "\n")
        f.write("%10.5f%10.5f%10.5f\n" % tuple(merged))

    prot_entries, src_lines = parse_molecules(args.topol)
    if not prot_entries:
        raise SystemExit("no protein molecule in [ molecules ] of %s" % args.topol)
    lig_name = moleculetype_name(args.lig_itp)

    out = []
    for L in src_lines:
        s = L.strip()
        if s.startswith("[ molecules ]"):
            break
        if args.ff_dir:
            ffdir = args.ff_dir.rstrip("/")
            if not ffdir.endswith(".ff"):
                ffdir = os.path.join(ffdir, "PROTEIN_FF_NAME")
            L = re.sub(r'"[^"]*?\.ff/forcefield\.itp"',
                       '"%s/forcefield.itp"' % ffdir, L)
        out.append(L)

    out.append('#include "%s"' % os.path.basename(args.lig_itp))
    out.append("")
    out.append("[ molecules ]")
    out.append("; Compound        #mols")
    for name, cnt in prot_entries:
        out.append("%-16s %d" % (name, cnt))
    out.append("%-16s %d" % (lig_name, 1))
    with open(out_top, "w") as f:
        f.write("\n".join(out) + "\n")

    if os.path.dirname(os.path.abspath(args.lig_itp)) != os.getcwd():
        shutil.copy(args.lig_itp, os.path.basename(args.lig_itp))


if __name__ == "__main__":
    main()
