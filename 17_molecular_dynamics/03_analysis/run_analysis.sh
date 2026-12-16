#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
PROD="../02_production"

printf 'Protein\nSystem\n' | gmx trjconv -s "$PROD/md.tpr" -f "$PROD/md.xtc" \
    -o md_center.xtc -pbc mol -center -ur compact -tu ns
printf 'Backbone\nnon-Water\n' | gmx trjconv -s "$PROD/md.tpr" -f md_center.xtc \
    -o md_fit.xtc -fit rot+trans -tu ns
printf 'Backbone\nBackbone\n' | gmx rms -s "$PROD/md.tpr" -f md_fit.xtc \
    -o rmsd_backbone.xvg -tu ns -n "$PROD/index.ndx"
printf 'Backbone\nUNL\n' | gmx rms -s "$PROD/md.tpr" -f md_fit.xtc \
    -o rmsd_ligand.xvg -tu ns -n "$PROD/index.ndx"
printf 'C-alpha\n' | gmx rmsf -s "$PROD/md.tpr" -f md_fit.xtc \
    -o rmsf_ca.xvg -res -n "$PROD/index.ndx"
printf 'Protein\n' | gmx gyrate -s "$PROD/md.tpr" -f md_fit.xtc \
    -o gyrate.xvg -n "$PROD/index.ndx"
printf 'Protein\n' | gmx sasa -s "$PROD/md.tpr" -f md_fit.xtc \
    -o sasa.xvg -surface Protein -n "$PROD/index.ndx"
printf 'Protein\nUNL\n' | gmx hbond -s "$PROD/md.tpr" -f md_fit.xtc \
    -num hbnum.xvg -n "$PROD/index.ndx"
printf 'UNL\nProtein\n' | gmx mindist -s "$PROD/md.tpr" -f md_fit.xtc \
    -od mindist.xvg -n "$PROD/index.ndx"
