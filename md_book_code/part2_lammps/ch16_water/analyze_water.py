"""
Chapter 16 - analyse in.spce_water: density, energy, g_OO(r), diffusion.
"""
import sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.append("../../tools")
from mdio import read_ave_time

avg = read_ave_time("averages.dat")
print(f"density         = {avg['v_rho'][-1]:.4f} g/cm^3")
print(f"potential energy = {avg['v_epot'][-1]:.2f} kcal/mol per molecule"
      f" = {avg['v_epot'][-1] * 4.184:.1f} kJ/mol")

step, rdf = read_ave_time("rdf_OO.dat")
r, g = rdf[:, 1], rdf[:, 2]
print(f"g_OO(r): first peak at {r[np.argmax(g)]:.2f} A, height {g.max():.2f}")

d = read_ave_time("msd_O.dat")
t = d["TimeStep"] * 2.0 / 1000.0                    # ps (2 fs steps)
msd = d["c_msdO[4]"]                                 # A^2
fit = t > 10.0
slope = np.polyfit(t[fit], msd[fit], 1)[0]           # A^2/ps
D = slope / 6.0 * 1e-8                               # m^2/s
print(f"self-diffusion D = {D:.2e} m^2/s  (experiment at 298 K: 2.3e-09)")

fig, ax = plt.subplots(1, 2, figsize=(10, 3.5))
ax[0].plot(r, g)
ax[0].set(xlabel="r (A)", ylabel="g_OO(r)", title="Oxygen-oxygen RDF")
ax[1].plot(t, msd)
ax[1].set(xlabel="time (ps)", ylabel="MSD of O (A^2)", title="Diffusion")
fig.tight_layout()
fig.savefig("water.png", dpi=150)
print("saved water.png")
