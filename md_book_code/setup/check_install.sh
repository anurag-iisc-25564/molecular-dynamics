#!/bin/bash
# check_install.sh - is everything installed?   bash setup/check_install.sh
echo "== programs"
for prog in python lmp gmx; do
    if command -v "$prog" > /dev/null; then
        echo "  found   $prog -> $(command -v $prog)"
    else
        echo "  MISSING $prog   (see Chapter 2)"
    fi
done
echo "== Python packages"
python -c "import numpy, scipy, matplotlib; print('  numpy', numpy.__version__, '| scipy', scipy.__version__, '| matplotlib', matplotlib.__version__)"
if command -v lmp > /dev/null; then
    echo "== LAMMPS"
    lmp -h | grep -m1 "Simulator" | sed 's/^/  /'
    lmp -h | sed -n '/Installed packages:/,/^$/p' | head -n 12
fi
if command -v gmx > /dev/null; then
    echo "== GROMACS"
    gmx --version 2>/dev/null | grep -E "GROMACS version|Precision|GPU support|MPI library" | sed 's/^/  /'
fi
