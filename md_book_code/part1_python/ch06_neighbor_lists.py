"""
Chapter 6 - Making MD fast: cell lists and neighbour lists.

We find all pairs closer than rc in three ways and check that they agree:
  1. brute force: test every pair             (cost grows like N^2)
  2. our own cell list                        (cost grows like N)
  3. scipy's k-d tree with periodic box       (what mdlib.py uses)
Then we watch how often a Verlet list with a skin needs rebuilding.
"""
import time
import numpy as np
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
import bookstyle
import mdlib

rc, rho = 2.5, 0.8442
rng = np.random.default_rng(7)


def pairs_brute_force(x, L):
    i, j = np.triu_indices(len(x), k=1)
    d = x[i] - x[j]
    d -= L * np.round(d / L)
    keep = (d * d).sum(axis=1) < rc * rc
    return np.column_stack([i[keep], j[keep]])


def pairs_cell_list(x, L):
    n = int(L // rc)                       # cells per side, each at least rc wide
    assert n >= 3, "box too small for a cell list"
    cell = np.floor((x % L) / (L / n)).astype(int) % n       # (cx, cy, cz)
    flat = (cell[:, 0] * n + cell[:, 1]) * n + cell[:, 2]    # one number per cell
    members = [np.where(flat == c)[0] for c in range(n ** 3)]
    found = []
    for cx in range(n):
        for cy in range(n):
            for cz in range(n):
                a = members[(cx * n + cy) * n + cz]
                for dx in (-1, 0, 1):              # this cell and its 26 neighbours
                    for dy in (-1, 0, 1):
                        for dz in (-1, 0, 1):
                            b = members[(((cx + dx) % n) * n + (cy + dy) % n) * n
                                        + (cz + dz) % n]
                            if len(a) == 0 or len(b) == 0:
                                continue
                            i = np.repeat(a, len(b))
                            j = np.tile(b, len(a))
                            keep = i < j               # count each pair once
                            i, j = i[keep], j[keep]
                            d = x[i] - x[j]
                            d -= L * np.round(d / L)
                            close = (d * d).sum(axis=1) < rc * rc
                            found.append(np.column_stack([i[close], j[close]]))
    return np.vstack(found)


def pairs_kdtree(x, L):
    tree = cKDTree(x % L, boxsize=L)
    return tree.query_pairs(rc, output_type="ndarray")


def best_time(func, *args, repeat=3):
    best = 1e9
    for _ in range(repeat):
        t0 = time.perf_counter()
        out = func(*args)
        best = min(best, time.perf_counter() - t0)
    return best, out


print("   N    pairs     brute force    cell list    k-d tree   (seconds)")
results = []
for n in (5, 6, 7, 8, 10, 12):
    x, L = mdlib.fcc_lattice(n, rho)
    x += rng.normal(scale=0.1, size=x.shape)       # shake the crystal a little
    N = len(x)
    t_cell, p_cell = best_time(pairs_cell_list, x, L, repeat=1)
    t_tree, p_tree = best_time(pairs_kdtree, x, L)
    same = {tuple(p) for p in np.sort(p_cell, 1)} == {tuple(p) for p in np.sort(p_tree, 1)}
    if N <= 2048:
        t_brute, p_brute = best_time(pairs_brute_force, x, L, repeat=1)
        same = same and len(p_brute) == len(p_tree)
        brute = f"{t_brute:10.4f}"
    else:
        t_brute, brute = np.nan, "   (skipped)"
    results.append((N, t_brute, t_cell, t_tree))
    print(f"{N:5d} {len(p_tree):8d}    {brute}   {t_cell:10.4f}  {t_tree:10.4f}"
          f"   {'same pairs' if same else 'MISMATCH!'}")

res = np.array(results)
fig, ax = plt.subplots(figsize=(6, 3.6))
ax.loglog(res[:, 0], res[:, 1], "o-", label="brute force (all pairs)")
ax.loglog(res[:, 0], res[:, 2], "s-", label="our cell list")
ax.loglog(res[:, 0], res[:, 3], "^-", label="k-d tree (scipy)")
ax.set(xlabel="number of atoms N", ylabel="time to find all pairs (s)",
       title="Pair search: $N^2$ versus $N$")
ax.legend()
fig.savefig("fig_ch06_scaling.png")

# ---------------------------------------------------------- Verlet list in action
print("\nVerlet list with skin 0.3: 2000 steps of a liquid at T* = 1.0")
x, L = mdlib.fcc_lattice(6, rho)
v = mdlib.random_velocities(len(x), 2.0, rng)      # hot start melts the crystal
md = mdlib.LJSystem(x, v, L, rc=2.5, dt=0.005, skin=0.3)
mdlib.run(md, 1000, thermostat=lambda s: mdlib.rescale(s, 1.0))
md.n_builds = 0
t0 = time.perf_counter()
mdlib.run(md, 2000)
elapsed = time.perf_counter() - t0
print(f"  {md.N} atoms: list rebuilt {md.n_builds} times in 2000 steps"
      f" (every {2000 / md.n_builds:.1f} steps on average)")
print(f"  speed: {2000 / elapsed:.0f} steps per second"
      f" = {md.N * 2000 / elapsed / 1e3:.0f} thousand atom-steps per second")
print("saved fig_ch06_scaling.png")
