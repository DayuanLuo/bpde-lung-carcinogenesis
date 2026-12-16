#!/usr/bin/env python3
import argparse
import os
import re
import shutil


def read_gaff_types(lig_itp):
    txt = open(lig_itp, encoding="utf-8", errors="replace").read()
    if "[ atomtypes ]" not in txt:
        raise SystemExit("no [ atomtypes ] section in %s" % lig_itp)
    blk = txt.split("[ atomtypes ]", 1)[1].split("]", 1)[0]
    rows = []
    for line in blk.splitlines():
        s = line.strip()
        if not s or s.startswith(";") or s.startswith("["):
            continue
        p = s.split()
        if len(p) < 3:
            continue
        rows.append((p[0], p[2], s))
    if not rows:
        raise SystemExit("no atom types parsed from %s" % lig_itp)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lig-itp", required=True)
    ap.add_argument("--ff-src", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--strip-lig-itp", default=None)
    args = ap.parse_args()

    rows = read_gaff_types(args.lig_itp)

    if os.path.exists(args.out_dir):
        shutil.rmtree(args.out_dir)
    shutil.copytree(args.ff_src, args.out_dir)

    fn_nb = os.path.join(args.out_dir, "ffnonbonded.itp")
    with open(fn_nb, "a", encoding="utf-8") as f:
        f.write("\n")
        for _, _, s in rows:
            f.write(s + "\n")

    fn_atp = os.path.join(args.out_dir, "atomtypes.atp")
    if os.path.exists(fn_atp):
        with open(fn_atp, "a", encoding="utf-8") as f:
            for name, mass, _ in rows:
                f.write(" %-10s %s  ;\n" % (name, mass))

    if args.strip_lig_itp:
        txt = open(args.lig_itp, encoding="utf-8", errors="replace").read()
        out = re.sub(r"\n[ \t]*\[ atomtypes \].*?(?=\n[ \t]*\[)", "\n", txt, flags=re.S)
        open(args.strip_lig_itp, "w", encoding="utf-8").write(out)


if __name__ == "__main__":
    main()
