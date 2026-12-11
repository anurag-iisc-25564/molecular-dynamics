"""
Chapter 8 - Measuring things: energy, pressure, g(r), diffusion.

We simulate the NIST benchmark state of the Lennard-Jones liquid
    T* = 0.85, rho* = 0.776, N = 500, cutoff 3.0 + tail corrections, dt = 0.005
and compare with the published reference values (NIST Standard Reference
Simulation Website): U/N = -5.517, P = 0.030, D = 0.061.

Protocol (same as NIST): equilibrate, then run plain NVE for 100 time units.
"""
import time
import numpy as np
import matplotlib.pyplot as plt
import bookstyle
import mdlib

rng = np.random.default_rng(2026)
T_target, rho, dt = 0.85, 0.776, 0.005

# ------------------------------------------------------------- set up
x, L = mdlib.fcc_lattice(5, rho)                       # 500 atoms
v = mdlib.random_velocities(len(x), T_target, rng)
md = mdlib.LJSystem(x, v, L, rc=3.0, dt=dt, skin=0.3, tail=True)
N = md.N
t0 = time.perf_counter()

# ------------------------------------------------------------- equilibrate
# 50 time units with a thermostat, then a final exact rescale to T_target
mdlib.run(md, 10000, thermostat=lambda s: mdlib.bussi(s, T_target, 0.5, rng))
mdlib.rescale(md, T_target)

# ------------------------------------------------------------- production (NVE)
n_prod = 20000                                         # 100 time units
T_s, U_s, P_s = [], [], []
pos, vel = [], []
rdf_sum, n_rdf = 0, 0
for step in range(1, n_prod + 1):
    md.step()
    T_s.append(md.temperature())
    U_s.append(md.potential_per_atom())
    P_s.append(md.pressure())
    if step % 5 == 0:
        vel.append(md.v.copy())                        # for the VACF
    if step % 10 == 0:
        pos.append(md.x.copy())                        # unwrapped, for the MSD
    if step % 50 == 0:
        counts, edges = mdlib.rdf_counts(md.x, L, r_max=L / 2, n_bins=200)
        rdf_sum = rdf_sum + counts
        n_rdf += 1
print(f"simulation took {time.perf_counter() - t0:.0f} s")

# ------------------------------------------------------------- averages
print(f"\nNIST benchmark: LJ liquid, N = {N}, rho* = {rho}, rc = 3.0 + tail")
print(f"{'quantity':10s} {'this code':>18s} {'NIST':>8s}")
for name, series, ref in (("T", T_s, 0.851), ("U/N", U_s, -5.517), ("P", P_s, 0.030)):
    mean, err = mdlib.block_average(series, n_blocks=10)
    print(f"{name:10s} {mean:10.4f} +/- {err:.4f} {ref:8.3f}")

# ------------------------------------------------------------- g(r)
r, g = mdlib.rdf_normalise(rdf_sum, edges, n_rdf, N, L)
k = np.argmax(g)
print(f"\ng(r): first peak at r = {r[k]:.3f} sigma, height {g[k]:.2f}")
np.savetxt("ch08_rdf_python.txt", np.column_stack([r, g]), fmt="%.5f",
           header="r  g(r)   LJ liquid T*=0.85 rho*=0.776 (Python, Chapter 8)")

# ------------------------------------------------------------- diffusion
pos = np.array(pos)
t_msd = np.arange(len(pos)) * 10 * dt
msd = mdlib.msd_fft(pos)
fit = (t_msd >= 5.0) & (t_msd <= 20.0)              # linear part
slope = np.polyfit(t_msd[fit], msd[fit], 1)[0]
D_msd = slope / 6.0

vel = np.array(vel)
t_vacf = np.arange(len(vel)) * 5 * dt
vacf = mdlib.vacf_fft(vel)
upto = t_vacf <= 5.0
trapz = getattr(np, "trapezoid", None) or np.trapz   # name differs in old NumPy
D_vacf = trapz(vacf[upto], t_vacf[upto]) / 3.0
print(f"D from MSD slope (Einstein):     {D_msd:.4f}   (NIST: 0.061)")
print(f"D from VACF integral (Green-Kubo): {D_vacf:.4f}")

# ------------------------------------------------------------- figures
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.plot(r, g, color=bookstyle.C[0])
ax.axhline(1, color=bookstyle.INK2, lw=0.8, ls="--")
ax.set(xlabel="r / σ", ylabel="g(r)", xlim=(0, L / 2),
       title="Radial distribution function, LJ liquid")
fig.savefig("fig_ch08_rdf.png")

fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
ax[0].plot(t_msd, msd, color=bookstyle.C[0], label="MSD from simulation")
ax[0].plot(t_msd, 6 * D_msd * t_msd + np.polyfit(t_msd[fit], msd[fit], 1)[1],
           color=bookstyle.INK, ls="--", lw=1.0, label=f"fit: 6Dt, D = {D_msd:.3f}")
ax[0].set(xlabel="time t (LJ units)", ylabel="MSD (σ²)", xlim=(0, 50),
          ylim=(0, 15), title="Mean-squared displacement")
ax[0].legend(loc="upper left")
ax[1].plot(t_vacf, vacf / vacf[0], color=bookstyle.C[1])
ax[1].axhline(0, color=bookstyle.INK2, lw=0.8)
ax[1].set(xlabel="time t (LJ units)", ylabel="normalised VACF", xlim=(0, 2),
          title="Velocity autocorrelation function")
fig.savefig("fig_ch08_msd_vacf.png")
print("saved fig_ch08_rdf.png, fig_ch08_msd_vacf.png and ch08_rdf_python.txt")
