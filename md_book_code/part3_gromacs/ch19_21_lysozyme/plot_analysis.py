"""
Chapter 21 - one figure with the six standard protein analyses.
Run in the folder where 4_analysis.sh wrote its .xvg files.
"""
import os
import sys
import matplotlib.pyplot as plt
sys.path.append("../../tools")
from mdio import read_xvg

panels = [("rmsd.xvg", "time (ns)", "backbone RMSD (nm)", "RMSD"),
          ("rmsf.xvg", "residue", "RMSF (nm)", "Flexibility per residue"),
          ("gyrate.xvg", "time (ps)", "Rg (nm)", "Radius of gyration"),
          ("hbond_protein.xvg", "time (ps)", "number", "H-bonds in the protein"),
          ("sasa.xvg", "time (ps)", "area (nm$^2$)", "Solvent accessible area"),
          ("dssp_count.xvg", "time (ps)", "residues", "Secondary structure")]

fig, axes = plt.subplots(2, 3, figsize=(13, 6.5))
for ax, (name, xlabel, ylabel, title) in zip(axes.flat, panels):
    if not os.path.exists(name):
        ax.set_title(f"{name} not found")
        continue
    data, legends = read_xvg(name)
    columns = range(1, data.shape[1]) if name == "dssp_count.xvg" else [1]
    for c in columns:
        label = legends[c - 1] if len(legends) >= c else None
        ax.plot(data[:, 0], data[:, c], label=label)
    if name == "dssp_count.xvg":
        ax.legend(fontsize=7, ncol=2)
    ax.set(xlabel=xlabel, ylabel=ylabel, title=title)
    print(f"{name:20s} mean of column 1 = {data[:, 1].mean():.3f}")
fig.tight_layout()
fig.savefig("lysozyme_analysis.png", dpi=150)
print("saved lysozyme_analysis.png")
