"""
Chapter 7 - Controlling temperature: four thermostats compared.

256 LJ atoms, liquid at density 0.8442. We first make a hot liquid (T* = 2),
then switch on each thermostat with target T* = 1.0 and record T every step.

Two questions:
  1. How quickly does each thermostat bring T to 1.0?
  2. Does it give the right *fluctuations*? In the canonical (NVT) ensemble
     the instantaneous temperature fluctuates with relative size
     sqrt(2 / (3N - 3)) = 0.0511 for N = 256.
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import gamma
import bookstyle
import mdlib

T0, tau = 1.0, 0.1
rng = np.random.default_rng(42)

# --- a hot, well-mixed liquid to start from (same for every thermostat)
x, L = mdlib.fcc_lattice(4, 0.8442)
v = mdlib.random_velocities(len(x), 2.0, rng)
hot = mdlib.LJSystem(x, v, L, rc=2.5, dt=0.005)
mdlib.run(hot, 2000, thermostat=lambda s: mdlib.rescale(s, 2.0))
N = hot.N
nf = 3 * N - 3

thermostats = {
    "velocity rescaling": lambda s: mdlib.rescale(s, T0),
    "Berendsen":          lambda s: mdlib.berendsen(s, T0, tau),
    "Bussi (CSVR)":       lambda s: mdlib.bussi(s, T0, tau, rng),
    "Langevin":           lambda s: mdlib.langevin(s, T0, 0.5 / tau, rng),
}

traces = {}
print(f"N = {N} atoms; canonical std(T)/<T> = sqrt(2/(3N-3)) = {np.sqrt(2/nf):.4f}\n")
print(f"{'thermostat':20s} {'<T>':>7s} {'std(T)/<T>':>11s}")
for name, thermo in thermostats.items():
    md = mdlib.LJSystem(hot.x, hot.v, L, rc=2.5, dt=0.005)
    approach = mdlib.run(md, 300, thermostat=thermo)        # 1.5 time units
    mdlib.run(md, 2000, thermostat=thermo)                   # settle
    sample = mdlib.run(md, 15000, thermostat=thermo)[:, 1]   # temperature
    traces[name] = (approach, sample)
    print(f"{name:20s} {sample.mean():7.4f} {sample.std() / sample.mean():11.4f}")

# --- for comparison: no thermostat at all (NVE) after cooling to T = 1
md = mdlib.LJSystem(hot.x, hot.v, L, rc=2.5, dt=0.005)
mdlib.run(md, 2000, thermostat=lambda s: mdlib.bussi(s, T0, tau, rng))
nve = mdlib.run(md, 15000)[:, 1]
print(f"{'none (NVE)':20s} {nve.mean():7.4f} {nve.std() / nve.mean():11.4f}")

# --- figure
fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
for n, (name, (approach, _)) in enumerate(traces.items()):
    ax[0].plot(approach[:, 0] * 0.005, approach[:, 1], color=bookstyle.C[n], label=name)
ax[0].axhline(T0, color=bookstyle.INK2, lw=0.8, ls="--")
ax[0].set(xlabel="time after switching on (LJ units)", ylabel="temperature T*",
          title="Cooling a hot liquid from T* = 2 to 1")
ax[0].legend()

bins = np.linspace(0.8, 1.2, 61)
for n, name in enumerate(["Berendsen", "Bussi (CSVR)", "Langevin"]):
    ax[1].hist(traces[name][1], bins=bins, density=True, histtype="step", lw=1.6,
               color=bookstyle.C[n + 1], label=name)
Tg = np.linspace(0.8, 1.2, 400)
ax[1].plot(Tg, gamma.pdf(Tg, a=nf / 2, scale=2 * T0 / nf), color=bookstyle.INK,
           ls="--", label="canonical theory")
ax[1].set(xlabel="instantaneous temperature T*", ylabel="probability density",
          title="Same average, different fluctuations")
ax[1].legend(loc="upper left")
fig.savefig("fig_ch07_thermostats.png")
print("\nsaved fig_ch07_thermostats.png")
