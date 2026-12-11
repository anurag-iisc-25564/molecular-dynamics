"""
Chapter 10 - plot the thermodynamic output of a LAMMPS run.
Usage:   python plot_thermo.py melt.log
"""
import sys
import matplotlib.pyplot as plt
sys.path.append("../../tools")
from mdio import read_lammps_log

logfile = sys.argv[1] if len(sys.argv) > 1 else "log.lammps"
run = read_lammps_log(logfile)[-1]                # the last 'run' in the file
print("columns found:", ", ".join(run))

fig, ax = plt.subplots(1, 2, figsize=(10, 3.5))
ax[0].plot(run["Time"], run["Temp"])
ax[0].set(xlabel="time (LJ units)", ylabel="temperature", title="Temperature")
for name in ("KinEng", "PotEng", "TotEng"):
    ax[1].plot(run["Time"], run[name], label=name)
ax[1].set(xlabel="time (LJ units)", ylabel="energy per atom", title="Energies")
ax[1].legend()
fig.tight_layout()
fig.savefig("thermo.png", dpi=150)
print("saved thermo.png")
