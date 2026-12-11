"""
Chapter 12 - analyse the LAMMPS output of in.lj_properties and compare it
with our own Python MD (Chapter 8) and with the NIST reference values.
Run in the folder where LAMMPS wrote rdf.dat, msd.dat, vacf.dat, averages.dat.
"""
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
sys.path.append("../../tools")
from mdio import read_ave_time

dt = 0.005
avg = read_ave_time("averages.dat")
print(f"<T>   = {avg['v_Tnow'][-1]:.4f}   (NIST 0.851)")
print(f"<U/N> = {avg['v_Unow'][-1]:.4f}   (NIST -5.517)")
print(f"<P>   = {avg['v_Pnow'][-1]:.4f}   (NIST 0.030)")

# ---- diffusion from the MSD: slope of the straight part / 6
msd = read_ave_time("msd.dat")
t, m = msd["TimeStep"] * dt, msd["c_myMSD[4]"]
fit = (t >= 5.0) & (t <= 20.0)
D_msd = np.polyfit(t[fit], m[fit], 1)[0] / 6.0

# ---- diffusion from the VACF: (1/3) * integral of <v(0).v(t)>
vacf = read_ave_time("vacf.dat")
tv, c = vacf["TimeStep"] * dt, vacf["c_myVACF[4]"]
keep = tv <= 2.0          # one time origin only: integrate the decayed part
D_vacf = np.sum(0.5 * (c[keep][1:] + c[keep][:-1]) * np.diff(tv[keep])) / 3.0
print(f"D (MSD)  = {D_msd:.4f}   (NIST 0.061)")
print(f"D (VACF) = {D_vacf:.4f}")

# ---- g(r), plotted on top of the Python result from Chapter 8
step, rdf = read_ave_time("rdf.dat")
r, g = rdf[:, 1], rdf[:, 2]
print(f"g(r) first peak at r = {r[np.argmax(g)]:.3f}, height {g.max():.2f}")
plt.plot(r, g, label="LAMMPS")
python_rdf = "../../part1_python/ch08_rdf_python.txt"
if os.path.exists(python_rdf):
    rp, gp = np.loadtxt(python_rdf, unpack=True)
    plt.plot(rp, gp, "--", label="our Python code (Ch. 8)")
plt.xlim(0, 3)
plt.xlabel("r (sigma)")
plt.ylabel("g(r)")
plt.legend()
plt.savefig("rdf_compare.png", dpi=150)
print("saved rdf_compare.png")
