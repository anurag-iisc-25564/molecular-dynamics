"""
Chapter 10 - read a LAMMPS trajectory into NumPy and compute g(r) with the
tools we wrote in Part I. Usage:   python rdf_from_dump.py melt.lammpstrj
"""
import sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.append("../../tools")
sys.path.append("../../part1_python")
from mdio import read_lammps_dump
import mdlib

frames = read_lammps_dump(sys.argv[1] if len(sys.argv) > 1 else "melt.lammpstrj")
print(f"read {len(frames)} frames with {len(frames[0]['id'])} atoms each")

frames = frames[len(frames) // 2:]          # skip the first half (still melting)
total = 0
for fr in frames:
    L = fr["box"][0, 1] - fr["box"][0, 0]   # cubic box
    x = np.column_stack([fr["x"], fr["y"], fr["z"]])
    counts, edges = mdlib.rdf_counts(x, L, r_max=L / 2, n_bins=150)
    total = total + counts
r, g = mdlib.rdf_normalise(total, edges, len(frames), len(x), L)
print(f"first peak of g(r) at r = {r[np.argmax(g)]:.3f}, height {g.max():.2f}")
plt.plot(r, g)
plt.xlabel("r (sigma)")
plt.ylabel("g(r)")
plt.savefig("rdf_from_dump.png", dpi=150)
print("saved rdf_from_dump.png")
