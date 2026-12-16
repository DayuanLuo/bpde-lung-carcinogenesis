#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

gmx_MMPBSA \
  -cs com.pdb -ci idx_c.ndx -cg PROT LIG -ct com_traj.pdb -cp com.top \
  -rs rec.pdb -ri idx_r.ndx -rg PROT -rt rec_traj.pdb -rp rec.top \
  -ls lig.pdb -li idx_l.ndx -lg LIG -lt lig_traj.pdb -lp lig.top \
  -i mmpbsa.in -o mmpbsa.out
