"""
mdlib.py - a small, readable molecular dynamics library (Chapters 6-8).

It contains the same physics as ch05_first_md.py, reorganised so that we can
reuse it: building a crystal, random velocities, a Verlet neighbour list,
Lennard-Jones forces, the velocity-Verlet step, three thermostats and the
analysis tools (radial distribution function, mean-squared displacement,
velocity autocorrelation, block averages).

Reduced LJ units throughout: sigma = epsilon = mass = kB = 1.
"""
import numpy as np
from scipy.spatial import cKDTree


# =====================================================================
# 1. Starting configuration
# =====================================================================
def fcc_lattice(n, rho):
    """n x n x n fcc unit cells (4 n^3 atoms) at number density rho."""
    a = (4.0 / rho) ** (1.0 / 3.0)
    basis = np.array([[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])
    cells = np.array([[i, j, k] for i in range(n)
                      for j in range(n) for k in range(n)], dtype=float)
    x = (cells[:, None, :] + basis[None, :, :]).reshape(-1, 3) * a
    return x, n * a


def temperature(v):
    """Instantaneous temperature, 3N-3 degrees of freedom (as in LAMMPS)."""
    return (v * v).sum() / (3 * len(v) - 3)


def random_velocities(N, T, rng):
    """Gaussian velocities, zero total momentum, scaled to exactly T."""
    v = rng.normal(size=(N, 3))
    v -= v.mean(axis=0)
    return v * np.sqrt(T / temperature(v))


# =====================================================================
# 2. The simulation object
# =====================================================================
class LJSystem:
    """N Lennard-Jones atoms in a cubic periodic box of length L.

    Positions self.x are never wrapped back into the box, so they are the
    'unwrapped' coordinates we need for the mean-squared displacement.
    """

    def __init__(self, x, v, L, rc=2.5, dt=0.005, skin=0.3, tail=False,
                 shift=False):
        self.x = np.array(x, dtype=float)
        self.v = np.array(v, dtype=float)
        self.N, self.L = len(self.x), float(L)
        self.rc, self.dt, self.skin, self.tail = rc, dt, skin, tail
        # shift=True lifts the potential so that it is exactly zero at rc
        self.e_shift = 4.0 * (rc ** -12 - rc ** -6) if shift else 0.0
        self.rho = self.N / self.L ** 3
        self.n_builds = 0
        self.build_neighbor_list()
        self.compute_forces()

    # ----- Verlet neighbour list -------------------------------------
    def build_neighbor_list(self):
        """All pairs closer than rc + skin, found with a k-d tree."""
        tree = cKDTree(self.x % self.L, boxsize=self.L)
        self.pairs = tree.query_pairs(self.rc + self.skin, output_type="ndarray")
        self.x_at_build = self.x.copy()
        self.n_builds += 1

    def maybe_rebuild(self):
        """Rebuild only when some atom has moved more than skin/2."""
        moved = self.x - self.x_at_build
        if (moved * moved).sum(axis=1).max() > (0.5 * self.skin) ** 2:
            self.build_neighbor_list()

    # ----- forces ----------------------------------------------------
    def compute_forces(self):
        i, j = self.pairs[:, 0], self.pairs[:, 1]
        d = self.x[i] - self.x[j]
        d -= self.L * np.round(d / self.L)          # minimum image
        r2 = (d * d).sum(axis=1)
        inside = r2 < self.rc ** 2
        i, j, d, r2 = i[inside], j[inside], d[inside], r2[inside]
        inv6 = 1.0 / r2 ** 3
        self.epair = (4.0 * inv6 * (inv6 - 1.0) - self.e_shift).sum()
        fr = 24.0 * inv6 * (2.0 * inv6 - 1.0) / r2  # |F|/r
        self.virial = (fr * r2).sum()
        fij = d * fr[:, None]
        f = np.zeros_like(self.x)
        for k in range(3):
            f[:, k] = (np.bincount(i, fij[:, k], self.N)
                       - np.bincount(j, fij[:, k], self.N))
        self.f = f

    # ----- one time step ----------------------------------------------
    def step(self):
        """Velocity Verlet (mass = 1)."""
        self.v += 0.5 * self.dt * self.f
        self.x += self.dt * self.v
        self.maybe_rebuild()
        self.compute_forces()
        self.v += 0.5 * self.dt * self.f

    # ----- measured quantities -------------------------------------------
    def kinetic(self):
        return 0.5 * (self.v * self.v).sum()

    def temperature(self):
        return temperature(self.v)

    def potential_per_atom(self):
        u = self.epair / self.N
        if self.tail:   # energy of the neighbours beyond rc (g(r) = 1 there)
            u += 8.0 / 3.0 * np.pi * self.rho * (self.rc ** -9 / 3.0 - self.rc ** -3)
        return u

    def pressure(self):
        V = self.L ** 3
        p = (self.N - 1) * self.temperature() / V + self.virial / (3.0 * V)
        if self.tail:
            p += 16.0 / 3.0 * np.pi * self.rho ** 2 * (2.0 / 3.0 * self.rc ** -9
                                                        - self.rc ** -3)
        return p


# =====================================================================
# 3. Thermostats (call one of these after every step)
# =====================================================================
def rescale(sys, T0):
    """Brute force: set the temperature to exactly T0 every step."""
    sys.v *= np.sqrt(T0 / sys.temperature())


def berendsen(sys, T0, tau):
    """Gently pull T towards T0 with time constant tau."""
    lam2 = 1.0 + sys.dt / tau * (T0 / sys.temperature() - 1.0)
    sys.v *= np.sqrt(lam2)


def bussi(sys, T0, tau, rng):
    """Stochastic velocity rescaling (Bussi, Donadio & Parrinello 2007).
    Like Berendsen, but the kinetic energy gets the correct random kicks."""
    nf = 3 * sys.N - 3
    K, K0 = sys.kinetic(), 0.5 * nf * T0
    c = np.exp(-sys.dt / tau)
    r1 = rng.normal()
    s = rng.chisquare(nf - 1)
    K_new = (K + (1 - c) * (K0 * (s + r1 * r1) / nf - K)
             + 2.0 * r1 * np.sqrt(c * (1 - c) * K0 * K / nf))
    sys.v *= np.sqrt(K_new / K)


def langevin(sys, T0, gamma, rng):
    """Friction plus random kicks on every atom (exact Ornstein-Uhlenbeck step)."""
    c = np.exp(-gamma * sys.dt)
    sys.v = c * sys.v + np.sqrt((1 - c * c) * T0) * rng.normal(size=sys.v.shape)
    sys.v -= sys.v.mean(axis=0)          # keep the total momentum at zero


def run(sys, nsteps, thermostat=None, every=1):
    """Run nsteps; return rows of (step, T, U/N, P) every `every` steps."""
    rows = []
    for step in range(1, nsteps + 1):
        sys.step()
        if thermostat is not None:
            thermostat(sys)
        if step % every == 0:
            rows.append((step, sys.temperature(), sys.potential_per_atom(),
                         sys.pressure()))
    return np.array(rows)


# =====================================================================
# 4. Analysis tools
# =====================================================================
def rdf_counts(x, L, r_max, n_bins):
    """Histogram of pair distances for one snapshot (each pair once)."""
    tree = cKDTree(x % L, boxsize=L)
    pairs = tree.query_pairs(r_max, output_type="ndarray")
    d = x[pairs[:, 0]] - x[pairs[:, 1]]
    d -= L * np.round(d / L)
    r = np.sqrt((d * d).sum(axis=1))
    counts, edges = np.histogram(r, bins=n_bins, range=(0.0, r_max))
    return counts, edges


def rdf_normalise(counts, edges, n_frames, N, L):
    """Turn summed pair counts into g(r)."""
    r = 0.5 * (edges[1:] + edges[:-1])
    shell = 4.0 / 3.0 * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    ideal = shell * (N - 1) / L ** 3 * N / 2.0    # pairs expected in an ideal gas
    return r, counts / (n_frames * ideal)


def _autocorr_fft(a):
    """Average of a(t0) a(t0 + t) over all time origins t0, for every column."""
    n = a.shape[0]
    F = np.fft.rfft(a, n=2 * n, axis=0)
    ac = np.fft.irfft(F * np.conj(F), axis=0)[:n]
    return ac / (n - np.arange(n))[:, None]


def msd_fft(xu):
    """Mean-squared displacement from unwrapped positions xu[frame, atom, xyz],
    averaged over all atoms and all time origins (fast FFT method)."""
    n = xu.shape[0]
    a = xu.reshape(n, -1)
    d2 = a * a
    total = d2.sum(axis=0)
    csum = np.cumsum(d2, axis=0)
    m = np.arange(n)
    head = csum[n - 1 - m]                                  # sum_{k <= n-1-m}
    tail = total - np.vstack([np.zeros((1, a.shape[1])), csum[:-1]])  # sum_{k >= m}
    s1 = (head + tail) / (n - m)[:, None]
    msd = s1 - 2.0 * _autocorr_fft(a)
    return msd.reshape(n, xu.shape[1], 3).sum(axis=2).mean(axis=1)


def vacf_fft(v):
    """Velocity autocorrelation <v(0).v(t)> from v[frame, atom, xyz]."""
    n = v.shape[0]
    ac = _autocorr_fft(v.reshape(n, -1))
    return ac.reshape(n, v.shape[1], 3).sum(axis=2).mean(axis=1)


def block_average(a, n_blocks=10):
    """Mean and its standard error from n_blocks block averages."""
    a = np.asarray(a)
    m = len(a) // n_blocks
    blocks = a[:m * n_blocks].reshape(n_blocks, m).mean(axis=1)
    return blocks.mean(), blocks.std(ddof=1) / np.sqrt(n_blocks)
