"""
Chapter 3 - The physics toolkit: potentials, forces, units and temperature.

Part A: draw the Lennard-Jones potential and force for argon.
Part B: convert between real units and reduced LJ units.
Part C: temperature is kinetic energy - check it with random velocities
        drawn from the Maxwell-Boltzmann distribution.
"""
import numpy as np
import matplotlib.pyplot as plt
import bookstyle

kB    = 8.617333e-5          # eV/K
NA    = 6.02214076e23        # 1/mol
eps   = 119.8 * kB           # eV
sigma = 3.405                # A
mass  = 39.948               # g/mol
CONV  = 9648.533             # 1 eV/(g/mol) = 9648.533 A^2/ps^2

# ------------------------------------------------------------- Part A
r = np.linspace(3.0, 10.0, 600)
sr6 = (sigma / r) ** 6
U = 4 * eps * (sr6 ** 2 - sr6)                  # eV
F = 24 * eps * (2 * sr6 ** 2 - sr6) / r         # eV/A  (positive = repulsive)
r_min = 2 ** (1 / 6) * sigma
print("Part A: Lennard-Jones argon")
print(f"  U = 0 at r = sigma           = {sigma:.3f} A")
print(f"  minimum at r = 2^(1/6) sigma = {r_min:.3f} A, depth = {1000*eps:.2f} meV")
print(f"  U at r = 2.5 sigma           = {1000*np.interp(2.5*sigma, r, U):.3f} meV"
      f" ({np.interp(2.5*sigma, r, U)/eps:.4f} epsilon)")

fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
ax[0].plot(r, 1000 * U)
ax[0].axhline(0, color=bookstyle.INK2, lw=0.8)
ax[0].axvline(r_min, color=bookstyle.INK2, lw=0.8, ls="--")
ax[0].annotate("well depth $\\varepsilon$", xy=(r_min, -1000 * eps),
               xytext=(5.3, -8), arrowprops=dict(arrowstyle="->", color=bookstyle.INK2))
ax[0].set(xlim=(3, 10), ylim=(-12, 15), xlabel="distance r (Å)",
          ylabel="energy U (meV)", title="Lennard-Jones potential (argon)")
ax[1].plot(r, 1000 * F, color=bookstyle.C[1])
ax[1].axhline(0, color=bookstyle.INK2, lw=0.8)
ax[1].axvline(r_min, color=bookstyle.INK2, lw=0.8, ls="--")
ax[1].text(3.25, 10, "repulsive\n(F > 0)", fontsize=8.5, color=bookstyle.INK2)
ax[1].text(6.2, -6, "attractive (F < 0)", fontsize=8.5, color=bookstyle.INK2)
ax[1].set(xlim=(3, 10), ylim=(-12, 15), xlabel="distance r (Å)",
          ylabel="force F (meV/Å)", title="Force = minus the slope of U")
fig.savefig("fig_ch03_lj.png")

# ------------------------------------------------------------- Part B
tau = sigma * np.sqrt(mass / (eps * CONV))            # ps
rho_unit = 1 / sigma ** 3                             # atoms per A^3
mass_density = rho_unit * mass / NA * 1e24            # g/cm^3 for rho* = 1
p_unit = eps / sigma ** 3 * 1.602176634e-19 / 1e-30   # Pa
print("\nPart B: one reduced LJ unit expressed in real units (argon)")
print(f"  length       sigma        = {sigma:.3f} A")
print(f"  energy       epsilon      = {eps:.5f} eV")
print(f"  temperature  epsilon/kB   = {eps/kB:.1f} K")
print(f"  time         tau          = {tau:.3f} ps")
print(f"  density      1/sigma^3    = {mass_density:.4f} g/cm^3")
print(f"  pressure     eps/sigma^3  = {p_unit/1e6:.1f} MPa = {p_unit/1e5:.0f} bar")
for Tstar, rhostar in ((0.85, 0.776), (1.44, 0.8442)):
    print(f"  T* = {Tstar:4.2f} -> {Tstar*eps/kB:6.1f} K;   rho* = {rhostar:.4f}"
          f" -> {rhostar*mass_density:.3f} g/cm^3")

# ------------------------------------------------------------- Part C
rng = np.random.default_rng(1)
N, T = 100_000, 300.0                       # 100,000 argon atoms at 300 K
s = np.sqrt(kB * T * CONV / mass)           # std. dev. of each component (A/ps)
v = rng.normal(0.0, s, size=(N, 3))
KE = 0.5 * mass * (v ** 2).sum() / CONV     # eV
T_measured = 2 * KE / (3 * N * kB)
speed = np.linalg.norm(v, axis=1)
v_p = np.sqrt(2 * kB * T * CONV / mass)     # most probable speed
print("\nPart C: temperature from kinetic energy (100,000 argon atoms)")
print(f"  target T = {T:.1f} K, measured T = 2 KE / (3 N kB) = {T_measured:.1f} K")
print(f"  mean speed: sampled {speed.mean():.3f} A/ps,"
      f" theory {np.sqrt(8 * kB * T * CONV / (np.pi * mass)):.3f} A/ps"
      f"  (= {100*speed.mean():.0f} m/s)")
print(f"  most probable speed (theory) = {v_p:.3f} A/ps")

c = np.linspace(0, 12, 300)
fMB = 4 * np.pi * (mass / (2 * np.pi * kB * T * CONV)) ** 1.5 * c ** 2 \
      * np.exp(-mass * c ** 2 / (2 * kB * T * CONV))
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.hist(speed, bins=80, density=True, color=bookstyle.C[0], alpha=0.35,
        label="sampled speeds")
ax.plot(c, fMB, color=bookstyle.INK, label="Maxwell-Boltzmann formula")
ax.set(xlabel="speed (Å/ps)", ylabel="probability density",
       title="Argon at 300 K", xlim=(0, 12))
ax.legend()
fig.savefig("fig_ch03_maxwell.png")
print("\nsaved fig_ch03_lj.png and fig_ch03_maxwell.png")
