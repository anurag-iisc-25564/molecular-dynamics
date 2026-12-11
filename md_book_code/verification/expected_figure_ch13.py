"""
expected_figure_ch13.py - the E(a) curve that in.cu_morse_scan + fit_ev.py
should give, drawn from the exact lattice sums in expected_values.py.
"""
import sys
import numpy as np
from scipy.optimize import curve_fit
sys.path.append("../part1_python")
import bookstyle
import matplotlib.pyplot as plt


def birch_murnaghan(V, E0, V0, B0, B0p):
    eta = (V0 / V) ** (2.0 / 3.0)
    return E0 + 9.0 * V0 * B0 / 16.0 * ((eta - 1) ** 3 * B0p + (eta - 1) ** 2 * (6 - 4 * eta))


a, E, P = np.loadtxt("../expected_outputs/ev_morse_expected.txt", unpack=True)
V = a ** 3 / 4
p, _ = curve_fit(birch_murnaghan, V, E, p0=(E.min(), V[np.argmin(E)], 1.0, 4.0))
Vf = np.linspace(V.min(), V.max(), 300)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
ax[0].plot(a, E, "o", color=bookstyle.C[0], label="LAMMPS (exact values)")
ax[0].plot((4 * Vf) ** (1 / 3), birch_murnaghan(Vf, *p), color=bookstyle.INK,
           lw=1.0, label="Birch-Murnaghan fit")
ax[0].set(xlabel="lattice constant a (Å)", ylabel="energy per atom (eV)",
          title="Morse copper: energy versus lattice constant")
ax[0].legend()
ax[1].plot(a, P / 1e4, "s-", color=bookstyle.C[1])
ax[1].axhline(0, color=bookstyle.INK2, lw=0.8)
ax[1].set(xlabel="lattice constant a (Å)", ylabel="pressure (GPa)",
          title="Pressure crosses zero at the minimum")
fig.savefig("../expected_figures/fig_ch13_morse_ev.png")
print("saved fig_ch13_morse_ev.png")
