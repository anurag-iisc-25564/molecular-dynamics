"""
expected_values.py - the numbers the book tells you to expect from LAMMPS,
worked out independently in Python (no LAMMPS or GROMACS needed).

    Ch.  9  step-0 thermo line of in.melt          (exact: perfect lattice)
    Ch. 13  Morse copper E(a) table and minimum    (exact lattice sums)
    Ch. 14  Young's modulus of Cu_u3 along [100]   (from its elastic constants)
    Ch. 16  SPC/E molecule: dipole, unit conversions
Runs in a few seconds.
"""
import sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.append("../part1_python")
import mdlib

# ---------------------------------------------------------------- Ch. 9
x, L = mdlib.fcc_lattice(5, 0.8442)
N = len(x)
md = mdlib.LJSystem(x, np.zeros_like(x), L, rc=2.5)
T = 3.0
ke = 1.5 * T * (N - 1) / N
press = (N - 1) * T / L ** 3 + md.virial / (3 * L ** 3)
print("Ch. 9  in.melt, step 0 (500 atoms):")
print(f"       Temp 3   E_pair {md.epair / N:.7f}   E_mol 0"
      f"   TotEng {md.epair / N + ke:.7f}   Press {press:.7f}")
print(f"       lattice spacing a = {(4 / 0.8442) ** (1 / 3):.7f}")

# ---------------------------------------------------------------- Ch. 13
D0, alpha, r0, rc = 0.3429, 1.3588, 2.866, 9.0


def morse_energy_per_atom(a, n=6, with_pressure=False):
    x, L = mdlib.fcc_lattice(n, 4.0 / a ** 3)
    pairs = cKDTree(x % L, boxsize=L).query_pairs(rc, output_type="ndarray")
    d = x[pairs[:, 0]] - x[pairs[:, 1]]
    d -= L * np.round(d / L)
    r = np.sqrt((d * d).sum(axis=1))
    ex = np.exp(-alpha * (r - r0))
    e = D0 * (ex * ex - 2 * ex)
    if not with_pressure:
        return e.sum() / len(x)
    F = 2 * alpha * D0 * (ex * ex - ex)              # -dU/dr (positive = repulsive)
    P = (F * r).sum() / (3 * L ** 3) * 1.602176634e6  # virial pressure in bar
    return e.sum() / len(x), P


print("\nCh. 13 in.cu_morse_scan, energy per atom (eV):")
grid = np.round(np.arange(3.40, 3.901, 0.05), 2)
EP = np.array([morse_energy_per_atom(a, with_pressure=True) for a in grid])
E = EP[:, 0]
with open("../expected_outputs/ev_morse_expected.txt", "w") as f:
    for a, (e, P) in zip(grid, EP):
        print(f"       a = {a:.2f} A   E = {e:.6f}   P = {P:.1f} bar")
        f.write(f"{a:.2f} {e:.6f} {P:.1f}\n")
fine = np.linspace(3.55, 3.70, 301)
Ef = np.array([morse_energy_per_atom(a) for a in fine])
k = np.argmin(Ef)
V = fine ** 3 / 4
c = np.polyfit(V[k - 20:k + 21], Ef[k - 20:k + 21], 2)
B = V[k] * 2 * c[0] * 160.2177
print(f"       minimum: a0 = {fine[k]:.4f} A, E_coh = {Ef[k]:.4f} eV/atom, B = {B:.0f} GPa")

# ---------------------------------------------------------------- Ch. 13/14 EAM
C11, C12, C44 = 167.265, 124.153, 76.447      # GPa, NIST IPR for Cu_u3.eam
E100 = (C11 - C12) * (C11 + 2 * C12) / (C11 + C12)
print("\nCh. 13-15 Cu_u3.eam reference values (NIST Interatomic Potentials Repository):")
print("       a0 = 3.615 A, E_coh = -3.54 eV, E_vac = 1.284 eV, T_melt about 1280 K")
print(f"       C11 = {C11} GPa, C12 = {C12} GPa, C44 = {C44} GPa")
print(f"       bulk modulus (C11 + 2 C12)/3 = {(C11 + 2 * C12) / 3:.1f} GPa")
print(f"       Young's modulus along [100] = {E100:.1f} GPa")
print(f"       500-atom perfect crystal energy = 500 x (-3.54) = {-3.54 * 500:.0f} eV")

# ---------------------------------------------------------------- Ch. 16
qH, rOH, ang = 0.4238, 1.0, np.radians(109.47)
mu = 2 * qH * rOH * np.cos(ang / 2) * 4.80320
print("\nCh. 16 SPC/E water:")
print(f"       dipole moment = {mu:.3f} D")
print("       diffusion: 1 A^2/ps = 1e-8 m^2/s;  1 A^2/fs = 1e-5 m^2/s")
print("       energy: 1 kcal/mol = 4.184 kJ/mol = 0.0433641 eV")
