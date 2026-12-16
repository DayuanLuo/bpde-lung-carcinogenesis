#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
PROD="../02_production"
mkdir -p fel

printf 'C-alpha\nC-alpha\n' | gmx covar -s "$PROD/md.tpr" -f md_fit.xtc \
  -n "$PROD/index.ndx" -o fel/eigenval.xvg -v fel/eigenvec.trr \
  -av fel/avg.pdb -xpm fel/covar.xpm
printf 'C-alpha\n' | gmx anaeig -v fel/eigenvec.trr -s "$PROD/md.tpr" \
  -f md_fit.xtc -n "$PROD/index.ndx" -proj fel/proj.xvg -first 1 -last 2
