#!/bin/bash
# analyze_water.sh - Chapter 18: the standard GROMACS analysis tools.
set -e

# energies: choose terms by name; "0" ends the list
printf "Density\n0\n"     | gmx energy -f npt.edr -o density.xvg
printf "Potential\n0\n"   | gmx energy -f md.edr  -o potential.xvg
printf "Temperature\nPressure\n0\n" | gmx energy -f md.edr -o temp_press.xvg

# structure: oxygen-oxygen radial distribution function
gmx rdf -f md.xtc -s md.tpr -ref "name OW" -sel "name OW" -o rdf_OO.xvg

# dynamics: mean-squared displacement and diffusion coefficient of oxygen
gmx msd -f md.xtc -s md.tpr -sel "name OW" -o msd.xvg

echo "Finished. Next: python plot_water.py"
