#!/usr/bin/env python3
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "01_system_setup")
O = HERE
NPROT, NLIG = 8268, 37
FF = os.path.join(SRC, "forcefield", "forcefield.itp")
POSRE = os.path.join(SRC, "posre_protein.itp")
BPDE = os.path.join(SRC, "ligand_params", "bpde.itp")

lines = open(os.path.join(SRC, "complex.top")).read().splitlines()

ff_idx = next(i for i, L in enumerate(lines) if "forcefield.itp" in L)
ff_line = '#include "%s"' % FF

mt_start = next(i for i, L in enumerate(lines) if L.strip() == "[ moleculetype ]")
pos_inc = next(i for i, L in enumerate(lines) if "posre_protein.itp" in L)
pos_end = next(i for i in range(pos_inc, len(lines))
               if lines[i].strip() == "#endif")
prot_block = []
for L in lines[mt_start:pos_end + 1]:
    if "posre_protein.itp" in L:
        prot_block.append('#include "%s"' % POSRE)
    else:
        prot_block.append(L)

bpde_line = '#include "%s"' % BPDE


def write_top(fn, body, molecules):
    out = [ff_line, ""] + body + ["", "[ system ]", "CES1-BPDE", "",
                                  "[ molecules ]",
                                  "; Compound        #mols"] + molecules
    with open(os.path.join(O, fn), "w") as fh:
        fh.write("\n".join(out) + "\n")


write_top("com.top", prot_block + ["", bpde_line],
          ["Protein_chain_A     1", "bpde                1"])
write_top("rec.top", prot_block, ["Protein_chain_A     1"])
write_top("lig.top", [bpde_line], ["bpde                1"])


def write_ndx(fn, groups):
    with open(os.path.join(O, fn), "w") as fh:
        for name, atoms in groups.items():
            fh.write("[ %s ]\n" % name)
            for k in range(0, len(atoms), 15):
                fh.write(" ".join(str(a) for a in atoms[k:k + 15]) + "\n")


write_ndx("idx_c.ndx", {
    "PROT": list(range(1, NPROT + 1)),
    "LIG": list(range(NPROT + 1, NPROT + NLIG + 1)),
})
write_ndx("idx_r.ndx", {"PROT": list(range(1, NPROT + 1))})
write_ndx("idx_l.ndx", {"LIG": list(range(1, NLIG + 1))})

mmpbsa_in = """&general
  sys_name = 'CES1_BPDE',
  startframe = 1, endframe = 50, interval = 1,
  temperature = 298.15, verbose = 2, keep_files = 2,
  PBRadii = 4, source_force_field = 'amber',
/
&gb
  igb = 8, saltcon = 0.150, intdiel = 1.0, extdiel = 78.5, surften = 0.0072,
/
&decomp
  idecomp = 1, print_res = "within 6",
  dec_verbose = 3,
/
"""
with open(os.path.join(O, "mmpbsa.in"), "w") as fh:
    fh.write(mmpbsa_in)
