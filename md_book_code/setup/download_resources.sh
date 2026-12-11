#!/bin/bash
# download_resources.sh - fetch the few outside files this book needs.
# Run it once from anywhere:   bash setup/download_resources.sh
# Needs internet and the 'curl' program (standard on Linux, macOS and WSL).
set -e
cd "$(dirname "$0")/.."                 # the md_book_code folder

fetch () {                              # fetch URL TARGET
    if [ -s "$2" ]; then echo "  already there: $2"; return 0; fi
    echo "  downloading:   $2"
    curl -fsSL --retry 3 -o "$2" "$1"
}

echo "1. EAM potential for copper (Chapters 13-15)"
fetch https://raw.githubusercontent.com/lammps/lammps/develop/potentials/Cu_u3.eam \
      part2_lammps/potentials/Cu_u3.eam

echo "2. Optional: Mishin's copper potential, for the Chapter 14 exercises"
fetch https://raw.githubusercontent.com/lammps/lammps/develop/potentials/Cu_mishin1.eam.alloy \
      part2_lammps/potentials/Cu_mishin1.eam.alloy || echo "  (optional file skipped)"

echo "3. Lysozyme crystal structure 1AKI (Chapters 19-21)"
fetch https://files.rcsb.org/download/1AKI.pdb part3_gromacs/ch19_21_lysozyme/1AKI.pdb

echo "4. The SPC/E water box for LAMMPS (Chapter 16) is made locally:"
(cd part2_lammps/ch16_water && [ -s spce_512.data ] || python make_water_box.py)

echo "Done: all resources are in place."
