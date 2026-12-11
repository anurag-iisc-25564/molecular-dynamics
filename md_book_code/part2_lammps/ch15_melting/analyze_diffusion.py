"""
Chapter 15 - diffusion coefficient from msd_<T>K.txt files.
Usage:  python analyze_diffusion.py msd_1000K.txt msd_1600K.txt
"""
import sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.append("../../tools")
from mdio import read_ave_time

dt = 0.002                                          # ps per step
for name in sys.argv[1:]:
    d = read_ave_time(name)
    t, msd = d["TimeStep"] * dt, d["c_msd[4]"]       # ps, A^2
    late = t > 20.0                                  # ignore the first 20 ps
    slope = np.polyfit(t[late], msd[late], 1)[0]     # A^2 / ps
    D = slope / 6.0
    print(f"{name}: D = {D:.4f} A^2/ps = {D * 1e-8:.2e} m^2/s")
    plt.plot(t, msd, label=name)
plt.xlabel("time (ps)")
plt.ylabel("MSD (A^2)")
plt.legend()
plt.savefig("msd_compare.png", dpi=150)
print("saved msd_compare.png")
