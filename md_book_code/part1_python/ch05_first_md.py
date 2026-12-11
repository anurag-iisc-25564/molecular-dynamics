"""
Chapter 5 - A complete molecular dynamics program (about 100 lines).

500 Lennard-Jones atoms start on a perfect fcc crystal with a high
temperature (T* = 3.0). The crystal melts within a few hundred steps.

Reduced LJ units: sigma = epsilon = mass = kB = 1.
This is exactly the system of LAMMPS's classic 'melt' example (Chapter 9),
just smaller (500 instead of 4000 atoms).
"""
import numpy as np
import matplotlib.pyplot as plt
import bookstyle

# ------------------------------------------------------------ settings
n_cells = 5          # 5 x 5 x 5 fcc unit cells -> 4 * 125 = 500 atoms
rho     = 0.8442     # number density (atoms per sigma^3)
T_start = 3.0        # starting temperature
rc      = 2.5        # cutoff radius of the LJ potential
dt      = 0.005      # time step
nsteps  = 1000
thermo_every = 50    # print a line every 50 steps (like LAMMPS 'thermo')
rng = np.random.default_rng(87287)

# ------------------------------------------------------------ 1. fcc lattice
a = (4.0 / rho) ** (1.0 / 3.0)                     # cube edge of one unit cell
basis = np.array([[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])
cells = np.array([[i, j, k] for i in range(n_cells)
                  for j in range(n_cells) for k in range(n_cells)])
x = ((cells[:, None, :] + basis[None, :, :]).reshape(-1, 3)) * a
N = len(x)
L = n_cells * a                                     # box length
V = L ** 3

# ------------------------------------------------------------ 2. velocities
v = rng.normal(size=(N, 3))
v -= v.mean(axis=0)                                 # no overall drift
dof = 3 * N - 3                                     # degrees of freedom
v *= np.sqrt(T_start / ((v ** 2).sum() / dof))      # set T exactly

# ------------------------------------------------------------ 3. forces
I, J = np.triu_indices(N, k=1)                      # every pair i < j once


def compute_forces(x):
    """LJ forces, potential energy and virial - all pairs, minimum image."""
    d = x[I] - x[J]
    d -= L * np.round(d / L)                        # nearest periodic image
    r2 = (d ** 2).sum(axis=1)
    m = r2 < rc * rc                                # only pairs inside cutoff
    i, j, d, r2 = I[m], J[m], d[m], r2[m]
    inv6 = 1.0 / r2 ** 3
    epot = (4.0 * inv6 * (inv6 - 1.0)).sum()
    fr = 24.0 * inv6 * (2.0 * inv6 - 1.0) / r2      # |F| / r
    virial = (fr * r2).sum()                        # sum of r_ij . F_ij
    fij = d * fr[:, None]
    f = np.zeros_like(x)
    for k in range(3):                              # add +F to i, -F to j
        f[:, k] = (np.bincount(i, fij[:, k], N)
                   - np.bincount(j, fij[:, k], N))
    return f, epot, virial


def thermo(step, v, epot, virial):
    ke = 0.5 * (v ** 2).sum()
    T = 2.0 * ke / dof
    press = (N - 1) * T / V + virial / (3.0 * V)    # same formula as LAMMPS
    return step, T, epot / N, (ke + epot) / N, press


# ------------------------------------------------------------ 4. MD loop
f, epot, virial = compute_forces(x)
rows = [thermo(0, v, epot, virial)]
traj = open("ch05_melt.xyz", "w")
print(f"{N} atoms, box length {L:.4f}, density {N / V:.4f}")
print(f"{'Step':>6s} {'Temp':>10s} {'E_pair':>11s} {'TotEng':>11s} {'Press':>11s}")
print("%6d %10.6f %11.7f %11.7f %11.7f" % rows[0])
for step in range(1, nsteps + 1):
    v += 0.5 * dt * f                               # half kick
    x += dt * v                                     # drift
    f, epot, virial = compute_forces(x)             # new forces
    v += 0.5 * dt * f                               # half kick
    rows.append(thermo(step, v, epot, virial))
    if step % thermo_every == 0:
        print("%6d %10.6f %11.7f %11.7f %11.7f" % rows[-1])
        xw = x % L                                  # wrap into the box
        traj.write(f"{N}\nstep {step} box {L:.6f}\n")
        traj.writelines(f"Ar {p[0]:.5f} {p[1]:.5f} {p[2]:.5f}\n" for p in xw)
traj.close()

# ------------------------------------------------------------ 5. results
rows = np.array(rows)
E = rows[:, 3]
print(f"\ntotal energy per atom: start {E[0]:.6f}, end {E[-1]:.6f},"
      f" largest change {np.abs(E - E[0]).max():.2e}")
print("wrote ch05_melt.xyz (open it in OVITO or VMD)")

t = rows[:, 0] * dt
fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
ax[0].plot(t, rows[:, 1], color=bookstyle.C[0])
ax[0].set(xlabel="time (LJ units)", ylabel="temperature T*",
          title="Melting: kinetic energy turns into potential energy")
ax[1].plot(t, rows[:, 3] - rows[:, 2], label="kinetic")
ax[1].plot(t, rows[:, 2], label="potential")
ax[1].plot(t, rows[:, 3], color=bookstyle.INK, label="total")
ax[1].set(xlabel="time (LJ units)", ylabel="energy per atom",
          title="The total energy stays constant")
ax[1].legend(loc="center right")
fig.savefig("fig_ch05_melt.png")
print("saved fig_ch05_melt.png")
