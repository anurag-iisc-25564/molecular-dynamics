# Companion files for "Learning Molecular Simulation by Hands-On Coding"

A first course in molecular dynamics with Python, LAMMPS and GROMACS.
Every program in the book is here, in folders that follow the book's parts.

## Quick start

```bash
conda env create -f setup/environment.yml    # once (see setup/INSTALL.md, book Chapter 2)
conda activate mdbook                         # in every new terminal
bash setup/check_install.sh                   # is everything there?
bash setup/download_resources.sh              # once: Cu_u3.eam, 1AKI.pdb (needs internet)

cd part1_python && python ch01_two_atoms.py   # your first simulation
```

## Folders

| Folder | Book | Content |
|---|---|---|
| `setup/` | Ch. 2 | conda environment, install check, download script, install summary |
| `part1_python/` | Ch. 1-8 | MD from scratch: `ch01`...`ch08` scripts, `mdlib.py` (MD library), `bookstyle.py` (plot style) |
| `part2_lammps/` | Ch. 9-16 | one folder per chapter with LAMMPS inputs (`in.*`) and Python analysis scripts; `potentials/` |
| `part3_gromacs/` | Ch. 17-22 | water box and lysozyme: `.mdp` files, topology, numbered shell scripts; cluster scripts |
| `part4_practice/` | Ch. 23 | energy conservation, block averaging, Yeh-Hummer finite-size correction |
| `tools/` | Ch. 10 | `mdio.py`: readers for LAMMPS logs/dumps/`fix ave/time` files and GROMACS `.xvg`; `selftest_mdio.py` |
| `verification/` | Part II | independent calculation of the exact numbers quoted for LAMMPS runs |
| `expected_outputs/`, `expected_figures/` | all | what your runs should print and plot |

## What was tested, and how

* **Run while writing the book** (outputs in `expected_outputs/`, figures in `expected_figures/`):
  all Part I scripts, all Part IV scripts, `verification/*.py`, `tools/selftest_mdio.py`,
  and `part2_lammps/ch16_water/make_water_box.py`. The Python MD code reproduces the NIST
  benchmark for the Lennard-Jones liquid (U/N, P and D within statistical errors).
* **Analysis scripts for LAMMPS and GROMACS output** were run on test files written in the exact
  LAMMPS/GROMACS formats (including files produced by our own Python MD of the same systems).
* **LAMMPS and GROMACS inputs** could not be run where the book was written (no LAMMPS/GROMACS
  installation and no internet). They follow the current manuals (LAMMPS stable 30 Sep 2026,
  GROMACS 2026). The values the book tells you to expect come from exact calculations
  (`verification/expected_values.py`, e.g. the first thermo line of `in.melt` and the whole
  Morse copper E(a) table), from our Python MD of the same system, or from published reference
  data (NIST SRSW, NIST Interatomic Potentials Repository, literature on SPC/E water).
  If your run disagrees, see Chapter 24 (troubleshooting).

## Outside files (fetched by `setup/download_resources.sh`)

* `part2_lammps/potentials/Cu_u3.eam` - EAM copper (Foiles, Baskes & Daw 1986), from the LAMMPS repository
* `part2_lammps/potentials/Cu_mishin1.eam.alloy` - optional, Mishin et al. 2001
* `part3_gromacs/ch19_21_lysozyme/1AKI.pdb` - hen egg-white lysozyme, RCSB Protein Data Bank
