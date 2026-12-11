"""
Chapter 15 - volume and energy per atom versus temperature (in.cu_heating).
"""
import sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.append("../../tools")
from mdio import read_ave_time

d = read_ave_time("heating.txt")
T, v, e = d["v_T"], d["v_vatom"], d["v_eatom"]
jump = np.argmax(np.diff(v))                      # biggest step in volume
print(f"melting (superheated) near T = {T[jump]:.0f} K:"
      f" volume/atom {v[jump]:.3f} -> {v[jump + 1]:.3f} A^3")
fig, ax = plt.subplots(1, 2, figsize=(10, 3.5))
ax[0].plot(T, v)
ax[0].set(xlabel="temperature (K)", ylabel="volume per atom (A^3)")
ax[1].plot(T, e)
ax[1].set(xlabel="temperature (K)", ylabel="potential energy per atom (eV)")
fig.tight_layout()
fig.savefig("heating.png", dpi=150)
print("saved heating.png")
