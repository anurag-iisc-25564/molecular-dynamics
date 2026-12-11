"""
Chapter 16 - build a box of SPC/E water molecules for LAMMPS.

Molecules sit on a simple cubic grid with random orientations, at the
density of liquid water (0.997 g/cm^3). LAMMPS then minimises and melts it.
Writes a LAMMPS data file (atom_style full).

Usage:  python make_water_box.py            -> spce_512.data (8x8x8 molecules)
        python make_water_box.py 10         -> spce_1000.data
"""
import sys
import numpy as np

n = int(sys.argv[1]) if len(sys.argv) > 1 else 8      # molecules per side
N = n ** 3
NA = 6.02214076e23
m_O, m_H = 15.9994, 1.008                             # g/mol
q_O, q_H = -0.8476, 0.4238                            # SPC/E charges (e)
r_OH, angle = 1.0, np.radians(109.47)                 # SPC/E geometry

# ---- box length from the density
mass_g = N * (m_O + 2 * m_H) / NA
L = (mass_g / 0.997 * 1e24) ** (1 / 3)                # Angstrom
spacing = L / n

# ---- one water molecule in its own frame (O at the origin)
half = angle / 2
mol = np.array([[0.0, 0.0, 0.0],
                [r_OH * np.sin(half), 0.0, r_OH * np.cos(half)],
                [-r_OH * np.sin(half), 0.0, r_OH * np.cos(half)]])


def random_rotation(rng):
    """Uniformly random 3x3 rotation matrix (from a random unit quaternion)."""
    q = rng.normal(size=4)
    a, b, c, d = q / np.linalg.norm(q)
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d),     2*(b*d+a*c)],
                     [2*(b*c+a*d),     a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c),     2*(c*d+a*b),     a*a-b*b-c*c+d*d]])


rng = np.random.default_rng(16)
centres = (np.array([[i, j, k] for i in range(n) for j in range(n)
                     for k in range(n)]) + 0.5) * spacing
xyz = np.vstack([c + mol @ random_rotation(rng).T for c in centres])

# ---- sanity checks
d = xyz[:, None, :] - xyz[None, :, :]
d -= L * np.round(d / L)
dist = np.sqrt((d ** 2).sum(-1))
same_molecule = np.repeat(np.arange(N), 3)
other = same_molecule[:, None] != same_molecule[None, :]
dipole = q_H * (mol[1] + mol[2])      # e*A (O sits at the origin)
print(f"{N} molecules, {3 * N} atoms, box {L:.4f} A,"
      f" density {mass_g / (L * 1e-8) ** 3:.4f} g/cm^3")
print(f"closest atoms in different molecules: {dist[other].min():.3f} A")
print(f"dipole moment of one molecule: {np.linalg.norm(dipole) * 4.80320:.3f} D")
print(f"total charge: {N * (q_O + 2 * q_H):+.6f} e")

# ---- write the LAMMPS data file
name = f"spce_{N}.data"
with open(name, "w") as f:
    f.write(f"LAMMPS data file: {N} SPC/E water molecules (Chapter 16)\n\n")
    f.write(f"{3 * N} atoms\n{2 * N} bonds\n{N} angles\n\n")
    f.write("2 atom types\n1 bond types\n1 angle types\n\n")
    for lo_hi in ("xlo xhi", "ylo yhi", "zlo zhi"):
        f.write(f"0.0 {L:.6f} {lo_hi}\n")
    f.write(f"\nMasses\n\n1 {m_O}  # O\n2 {m_H}  # H\n")
    f.write("\nAtoms  # full\n\n")
    for m in range(N):
        for k, (typ, q) in enumerate(((1, q_O), (2, q_H), (2, q_H))):
            x, y, z = xyz[3 * m + k] % L
            f.write(f"{3*m + k + 1} {m + 1} {typ} {q:.4f} {x:.5f} {y:.5f} {z:.5f}\n")
    f.write("\nBonds\n\n")
    for m in range(N):
        o = 3 * m + 1
        f.write(f"{2*m + 1} 1 {o} {o + 1}\n{2*m + 2} 1 {o} {o + 2}\n")
    f.write("\nAngles\n\n")
    for m in range(N):
        o = 3 * m + 1
        f.write(f"{m + 1} 1 {o + 1} {o} {o + 2}\n")
print(f"wrote {name}")
