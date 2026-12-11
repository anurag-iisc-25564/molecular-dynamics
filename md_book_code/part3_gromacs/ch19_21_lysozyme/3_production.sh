#!/bin/bash
# 3_production.sh - Chapter 20: unrestrained production MD.
# Add "-nb gpu" (or let GROMACS decide) if you have a GPU; see Chapter 22.
set -e
gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr
gmx mdrun -v -deffnm md
echo "Finished production. Next: bash 4_analysis.sh"
