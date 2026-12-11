"""
Chapter 13 - fit E(a) from in.cu_morse_scan with the Birch-Murnaghan
equation of state, the standard way to get the equilibrium lattice constant,
cohesive energy and bulk modulus of a crystal.
Usage:  python fit_ev.py ev_morse.txt
"""
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit


def birch_murnaghan(V, E0, V0, B0, B0p):
    """Third-order Birch-Murnaghan energy-volume curve."""
    eta = (V0 / V) ** (2.0 / 3.0)
    return E0 + 9.0 * V0 * B0 / 16.0 * ((eta - 1) ** 3 * B0p
                                         + (eta - 1) ** 2 * (6 - 4 * eta))


a, E, P = np.loadtxt(sys.argv[1] if len(sys.argv) > 1 else "ev_morse.txt", unpack=True)
V = a ** 3 / 4                                   # volume per atom (4 atoms per fcc cell)
k = np.argmin(E)
guess = (E[k], V[k], 1.0, 4.0)                   # B0 in eV/A^3 (1 eV/A^3 = 160.2 GPa)
(E0, V0, B0, B0p), _ = curve_fit(birch_murnaghan, V, E, p0=guess)
print(f"a0 = {(4 * V0) ** (1 / 3):.4f} A   E_coh = {E0:.4f} eV/atom"
      f"   B = {B0 * 160.2177:.0f} GPa   B' = {B0p:.2f}")

Vf = np.linspace(V.min(), V.max(), 300)
plt.plot(a, E, "o", label="LAMMPS")
plt.plot((4 * Vf) ** (1 / 3), birch_murnaghan(Vf, E0, V0, B0, B0p), label="Birch-Murnaghan fit")
plt.xlabel("lattice constant a (A)")
plt.ylabel("energy per atom (eV)")
plt.legend()
plt.savefig("ev_curve.png", dpi=150)
print("saved ev_curve.png")
