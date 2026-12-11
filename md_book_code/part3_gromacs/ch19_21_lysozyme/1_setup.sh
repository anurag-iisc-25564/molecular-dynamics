#!/bin/bash
# 1_setup.sh - Chapter 19: from a PDB file to a minimised protein in water.
set -e

# 0. the crystal structure of hen egg-white lysozyme (needs internet once)
if [ ! -f 1AKI.pdb ]; then
    curl -L -o 1AKI.pdb https://files.rcsb.org/download/1AKI.pdb
fi

# 1. remove the crystal waters (residue name HOH)
grep -v HOH 1AKI.pdb > 1AKI_clean.pdb

# 2. topology: OPLS-AA force field, SPC/E water, add hydrogens
gmx pdb2gmx -f 1AKI_clean.pdb -o processed.gro -p topol.top \
            -ff oplsaa -water spce -ignh

# 3. a cubic box with at least 1.0 nm between protein and box edge
gmx editconf -f processed.gro -o newbox.gro -c -d 1.0 -bt cubic

# 4. fill the box with water
gmx solvate -cp newbox.gro -cs spc216.gro -o solv.gro -p topol.top

# 5. neutralise: replace some water molecules by Cl- ions
gmx grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr
echo "SOL" | gmx genion -s ions.tpr -o solv_ions.gro -p topol.top \
                        -pname NA -nname CL -neutral

# 6. energy minimisation
gmx grompp -f em.mdp -c solv_ions.gro -p topol.top -o em.tpr
gmx mdrun -v -deffnm em
printf "Potential\n0\n" | gmx energy -f em.edr -o potential.xvg
echo "Finished setup. Next: bash 2_equilibrate.sh"
