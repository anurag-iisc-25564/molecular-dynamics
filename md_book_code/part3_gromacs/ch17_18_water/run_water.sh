#!/bin/bash
# run_water.sh - Chapter 17: a box of SPC/E water, from nothing to 1 ns.
# Run with:  bash run_water.sh        (about 5-20 minutes on a laptop)
set -e                                   # stop at the first error

cp topol_template.top topol.top          # fresh topology every time

# 1. fill a 3 nm cube with water (spc216.gro ships with GROMACS)
gmx solvate -cs spc216.gro -box 3.0 3.0 3.0 -o water.gro -p topol.top

# 2. energy minimisation
gmx grompp -f em.mdp -c water.gro -p topol.top -o em.tpr
gmx mdrun -v -deffnm em

# 3. NVT equilibration, 100 ps
gmx grompp -f nvt.mdp -c em.gro -p topol.top -o nvt.tpr
gmx mdrun -v -deffnm nvt

# 4. NPT equilibration, 100 ps
gmx grompp -f npt.mdp -c nvt.gro -t nvt.cpt -p topol.top -o npt.tpr
gmx mdrun -v -deffnm npt

# 5. production, 1 ns
gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr
gmx mdrun -v -deffnm md
echo "Finished. Next: bash analyze_water.sh"
