"""
Chapter 23 - Test 2: honest error bars with block averaging.

Successive MD samples are correlated, so the naive error  std/sqrt(n)
is too small. Group the data into blocks: once the blocks are longer than
the correlation time, the error estimate stops growing (a plateau).
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.append("../part1_python")
import mdlib
import bookstyle

rng = np.random.default_rng(11)
x, L = mdlib.fcc_lattice(4, 0.8442)
md = mdlib.LJSystem(x, mdlib.random_velocities(len(x), 1.0, rng), L)
mdlib.run(md, 2000, thermostat=lambda s: mdlib.bussi(s, 1.0, 0.5, rng))
data = mdlib.run(md, 40000, thermostat=lambda s: mdlib.bussi(s, 1.0, 0.5, rng))
U = data[:, 2]                                          # potential energy per atom

naive = U.std(ddof=1) / np.sqrt(len(U))
print(f"{len(U)} samples, mean U/N = {U.mean():.5f}")
print(f"naive error std/sqrt(n)     = {naive:.2e}")
sizes, errors = [], []
for m in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 4000):
    nb = len(U) // m
    blocks = U[:nb * m].reshape(nb, m).mean(axis=1)
    sizes.append(m)
    errors.append(blocks.std(ddof=1) / np.sqrt(nb))
    print(f"block length {m:5d} steps ({nb:5d} blocks): error = {errors[-1]:.2e}")
plateau = np.mean(errors[-4:-1])
print(f"plateau error = {plateau:.2e}  -> statistical inefficiency"
      f" s = {(plateau / naive) ** 2:.0f} steps")

fig, ax = plt.subplots(figsize=(6, 3.4))
ax.semilogx(sizes, errors, "o-")
ax.axhline(naive, color=bookstyle.INK2, ls="--", lw=0.8)
ax.text(1.2, naive * 1.15, "naive error (pretends samples are independent)",
        fontsize=8, color=bookstyle.INK2)
ax.set(xlabel="block length (MD steps)", ylabel="error of the mean U/N",
       title="Block averaging: the error grows, then levels off")
fig.savefig("fig_ch23_blocking.png")
print("saved fig_ch23_blocking.png")
