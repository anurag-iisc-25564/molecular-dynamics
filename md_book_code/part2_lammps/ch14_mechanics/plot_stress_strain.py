"""
Chapter 14 - stress-strain curve from in.cu_tensile.
Usage:  python plot_stress_strain.py   (reads stress_strain.txt)
"""
import sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.append("../../tools")
from mdio import read_ave_time

d = read_ave_time("stress_strain.txt")
strain, sxx = d["v_strain"], d["v_sxx"]
small = strain < 0.01                            # the straight, elastic part
E = np.polyfit(strain[small], sxx[small], 1)[0]
k = np.argmax(sxx)
print(f"Young's modulus (slope below 1 % strain): {E:.0f} GPa")
print(f"peak stress {sxx[k]:.2f} GPa at strain {strain[k]:.3f}")

plt.plot(100 * strain, sxx)
plt.plot(100 * strain[small], E * strain[small], "--", label=f"E = {E:.0f} GPa")
plt.xlabel("strain (%)")
plt.ylabel("stress (GPa)")
plt.title("Cu single crystal, [100], 300 K, 1e9 /s")
plt.legend()
plt.savefig("stress_strain.png", dpi=150)
print("saved stress_strain.png")
