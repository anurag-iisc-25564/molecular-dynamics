"""
Chapter 23 - Is my simulation right? Test 1: energy conservation in NVE.

Same liquid (256 LJ atoms, T* about 1, rho* = 0.8442), four settings:
  plain cut-off (the potential jumps at rc) versus shifted potential,
  and three time steps. We measure how the total energy wanders.
"""
import sys
import numpy as np
sys.path.append("../part1_python")
import mdlib

rng = np.random.default_rng(5)
x, L = mdlib.fcc_lattice(4, 0.8442)
start = mdlib.LJSystem(x, mdlib.random_velocities(len(x), 2.0, rng), L)
mdlib.run(start, 3000, thermostat=lambda s: mdlib.bussi(s, 1.0, 0.1, rng))

print(f"{'setting':30s} {'RMS fluctuation of E/N':>23s} {'largest |E - E0|':>17s}")
for label, shift, dt in (("plain cut-off, dt = 0.005", False, 0.005),
                         ("shifted,       dt = 0.010", True, 0.010),
                         ("shifted,       dt = 0.005", True, 0.005),
                         ("shifted,       dt = 0.002", True, 0.002)):
    md = mdlib.LJSystem(start.x, start.v, L, rc=2.5, dt=dt, shift=shift)
    n = int(round(25.0 / dt))                         # 25 time units
    E = []
    for _ in range(n):
        md.step()
        E.append((md.kinetic() + md.epair) / md.N)
    E = np.array(E)
    print(f"{label:30s} {E.std():23.2e} {np.abs(E - E[0]).max():17.2e}")
