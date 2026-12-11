#!/bin/bash
# 4_analysis.sh - Chapter 21: what did the protein do?
set -e

# 1. put the protein back in the middle of the box, molecules whole
printf "Protein\nSystem\n" | gmx trjconv -s md.tpr -f md.xtc -o md_center.xtc \
                                          -pbc mol -center

# 2. RMSD of the backbone: against the start of production (md.tpr)
#    and against the minimised crystal structure (em.tpr)
printf "Backbone\nBackbone\n" | gmx rms -s md.tpr -f md_center.xtc -o rmsd.xvg -tu ns
printf "Backbone\nBackbone\n" | gmx rms -s em.tpr -f md_center.xtc -o rmsd_xtal.xvg -tu ns

# 3. how much each residue moves (C-alpha RMSF)
printf "C-alpha\n" | gmx rmsf -s md.tpr -f md_center.xtc -o rmsf.xvg -res

# 4. compactness: radius of gyration
gmx gyrate -s md.tpr -f md_center.xtc -sel Protein -o gyrate.xvg

# 5. hydrogen bonds inside the protein and between protein and water
gmx hbond -s md.tpr -f md_center.xtc -r Protein -t Protein -num hbond_protein.xvg
gmx hbond -s md.tpr -f md_center.xtc -r Protein -t "resname SOL" -num hbond_water.xvg

# 6. solvent accessible surface area
gmx sasa -s md.tpr -f md_center.xtc -surface Protein -o sasa.xvg

# 7. secondary structure (helix, sheet, ...) per frame
gmx dssp -s md.tpr -f md_center.xtc -sel Protein -o dssp.dat -num dssp_count.xvg
echo "Finished analysis. Next: python plot_analysis.py"
