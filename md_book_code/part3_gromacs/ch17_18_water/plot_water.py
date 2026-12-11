"""
Chapter 18 - plot the GROMACS water analysis (density, g_OO(r), MSD).
Run in the folder with density.xvg, rdf_OO.xvg, msd.xvg and potential.xvg.
"""
import sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.append("../../tools")
from mdio import read_xvg

dens, _ = read_xvg("density.xvg")
rdf, _ = read_xvg("rdf_OO.xvg")
msd, _ = read_xvg("msd.xvg")
pot, _ = read_xvg("potential.xvg")
n_water = int(open("md.gro").readlines()[1]) // 3      # 3 atoms per water

second_half = dens[len(dens) // 2:, 1]
print(f"density (2nd half of NPT): {second_half.mean():.1f} kg/m^3")
print(f"potential energy: {pot[:, 1].mean() / n_water:.2f} kJ/mol per molecule")
k = np.argmax(rdf[:, 1])
print(f"g_OO(r): first peak at {rdf[k, 0]:.3f} nm, height {rdf[k, 1]:.2f}")
t, m = msd[:, 0], msd[:, 1]                             # ps, nm^2
fit = (t > 0.1 * t.max()) & (t < 0.9 * t.max())         # same range as gmx msd
D = np.polyfit(t[fit], m[fit], 1)[0] / 6 * 1e-6         # nm^2/ps -> m^2/s
print(f"D = {D:.2e} m^2/s   (experiment at 298 K: 2.30e-09)")

fig, ax = plt.subplots(1, 3, figsize=(12, 3.4))
ax[0].plot(dens[:, 0], dens[:, 1])
ax[0].set(xlabel="time (ps)", ylabel="density (kg/m$^3$)", title="NPT equilibration")
ax[1].plot(rdf[:, 0], rdf[:, 1])
ax[1].set(xlabel="r (nm)", ylabel="g$_{OO}$(r)", title="Structure", xlim=(0, 1.2))
ax[2].plot(t, m)
ax[2].set(xlabel="time (ps)", ylabel="MSD (nm$^2$)", title="Diffusion")
fig.tight_layout()
fig.savefig("water_gromacs.png", dpi=150)
print("saved water_gromacs.png")
