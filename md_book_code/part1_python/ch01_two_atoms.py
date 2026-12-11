"""
Chapter 1 - Your first molecular dynamics simulation: two argon atoms.

Two argon atoms attract and repel each other through the Lennard-Jones
potential. We start them at rest, let Newton's laws act, and watch the pair
vibrate like a tiny spring.

Units (the same as LAMMPS "metal" units):
    length  Angstrom (A)      time    picosecond (ps)
    energy  electron-volt (eV) mass   gram per mole (g/mol)
"""
import numpy as np
import matplotlib.pyplot as plt
import bookstyle                      # optional: only makes plots look nice

# ---------------------------------------------------------------- 1. physics
kB    = 8.617333e-5                   # Boltzmann constant (eV/K)
eps   = 119.8 * kB                    # LJ well depth for argon (eV)
sigma = 3.405                         # LJ diameter for argon (A)
mass  = 39.948                        # argon mass (g/mol)
CONV  = 9648.533                      # 1 eV/(A g/mol) = 9648.533 A/ps^2


def lj_energy(r):
    """Lennard-Jones pair energy (eV) at distance r (A)."""
    sr6 = (sigma / r) ** 6
    return 4.0 * eps * (sr6 * sr6 - sr6)


def lj_force(r):
    """Size of the LJ force (eV/A). Positive means 'push apart'."""
    sr6 = (sigma / r) ** 6
    return 24.0 * eps * (2.0 * sr6 * sr6 - sr6) / r


def forces(x):
    """Forces on the two atoms (1D: both sit on the x axis)."""
    f = lj_force(x[1] - x[0])
    return np.array([-f, +f])         # equal and opposite (Newton's 3rd law)


# ---------------------------------------------------------------- 2. MD loop
def simulate(r_start, dt=0.002, nsteps=4000):
    """Velocity-Verlet integration of the two-atom system."""
    x = np.array([0.0, r_start])      # positions (A)
    v = np.zeros(2)                   # velocities (A/ps), start at rest
    a = forces(x) / mass * CONV       # accelerations (A/ps^2)
    t_list, r_list, ke_list, pe_list = [], [], [], []
    for step in range(nsteps + 1):
        r = x[1] - x[0]
        ke = 0.5 * mass * (v ** 2).sum() / CONV      # kinetic energy (eV)
        t_list.append(step * dt)
        r_list.append(r)
        ke_list.append(ke)
        pe_list.append(lj_energy(r))
        # --- velocity Verlet: half kick, drift, new forces, half kick
        v += 0.5 * dt * a
        x += dt * v
        a = forces(x) / mass * CONV
        v += 0.5 * dt * a
    return (np.array(t_list), np.array(r_list),
            np.array(ke_list), np.array(pe_list))


def period_from_maxima(t, r):
    """Average time between successive maxima of r(t)."""
    i = np.where((r[1:-1] > r[:-2]) & (r[1:-1] >= r[2:]))[0] + 1
    return np.diff(t[i]).mean()


# ---------------------------------------------------------------- 3. run it
r_min = 2 ** (1 / 6) * sigma                     # bottom of the well
k = 57.146 * eps / sigma ** 2                    # spring constant at r_min
mu = mass / 2                                    # reduced mass
T_harm = 2 * np.pi / np.sqrt(k * CONV / mu)      # harmonic period (ps)

print(f"LJ argon: minimum at r = {r_min:.3f} A, well depth = {eps:.5f} eV")
print(f"Spring estimate of the vibration period: {T_harm:.3f} ps")

results = {}
for r0 in (3.90, 4.50):
    t, r, ke, pe = simulate(r0)
    E = ke + pe
    results[r0] = (t, r, ke, pe)
    print(f"start at r = {r0:.2f} A: period = {period_from_maxima(t, r):.3f} ps,"
          f" r swings between {r.min():.3f} and {r.max():.3f} A,"
          f" energy drift = {abs(E - E[0]).max():.1e} eV")

# ---------------------------------------------------------------- 4. plot
fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
for n, r0 in enumerate(results):
    t, r, ke, pe = results[r0]
    ax[0].plot(t, r, color=bookstyle.C[n], label=f"start at {r0:.2f} Å")
ax[0].axhline(r_min, color=bookstyle.INK2, lw=0.8, ls="--", label="bottom of the well")
ax[0].set(xlabel="time (ps)", ylabel="distance r (Å)", ylim=(3.45, 4.85),
          title="The pair vibrates like a spring")
ax[0].legend(loc="upper center", ncol=3, fontsize=8)

t, r, ke, pe = results[4.50]
ax[1].plot(t, 1000 * ke, label="kinetic")
ax[1].plot(t, 1000 * pe, label="potential")
ax[1].plot(t, 1000 * (ke + pe), color=bookstyle.INK, label="total")
ax[1].set(xlabel="time (ps)", ylabel="energy (meV)",
          title="Energy moves between kinetic and potential")
ax[1].legend(loc="center right")
for a in ax:
    a.set_xlim(0, 6)
fig.savefig("fig_ch01_two_atoms.png")
print("saved fig_ch01_two_atoms.png")
