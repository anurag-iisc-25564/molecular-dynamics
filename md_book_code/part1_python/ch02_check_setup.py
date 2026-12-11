"""
Chapter 2 - Check that your computer is ready for this book.

Run it with:   python ch02_check_setup.py
It reports the versions of the Python packages we use and whether the
LAMMPS (lmp) and GROMACS (gmx) programs can be found.
"""
import shutil
import subprocess
import sys

print(f"Python      {sys.version.split()[0]}")
for name in ("numpy", "scipy", "matplotlib"):
    try:
        module = __import__(name)
        print(f"{name:11s} {module.__version__}")
    except ImportError:
        print(f"{name:11s} MISSING  ->  conda install {name}")

for program, flag in (("lmp", "-h"), ("gmx", "--version")):
    path = shutil.which(program)
    if path is None:
        print(f"{program:11s} not found  ->  see Chapter 2 (conda install ...)")
        continue
    out = subprocess.run([program, flag], capture_output=True, text=True).stdout
    first = next((line for line in out.splitlines()
                  if "Simulator" in line or "LAMMPS (" in line
                  or "GROMACS version" in line), "")
    print(f"{program:11s} {path}   {first.strip()}")
