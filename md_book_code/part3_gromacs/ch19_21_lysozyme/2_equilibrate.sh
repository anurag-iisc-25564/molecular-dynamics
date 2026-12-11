#!/bin/bash
# 2_equilibrate.sh - Chapter 20: NVT then NPT, protein restrained.
set -e

gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr
gmx mdrun -v -deffnm nvt
printf "Temperature\n0\n" | gmx energy -f nvt.edr -o temperature.xvg

gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr
gmx mdrun -v -deffnm npt
printf "Pressure\nDensity\n0\n" | gmx energy -f npt.edr -o pressure_density.xvg
echo "Finished equilibration. Next: bash 3_production.sh"
