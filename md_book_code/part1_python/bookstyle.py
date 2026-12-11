"""
bookstyle.py - makes every figure in the book look the same.

You can ignore this file: it only sets fonts, line widths and a fixed,
colour-blind-safe colour order. Delete the "import bookstyle" line in any
script and it will still run (with matplotlib's default look).
"""
import matplotlib
matplotlib.use("Agg")            # draw to files, no window needed
import matplotlib.pyplot as plt

# Fixed colour order (blue, orange, aqua, yellow, magenta, green, violet, red)
C = ["#257de0", "#f47230", "#00b894", "#f2a600",
     "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"

plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 200, "savefig.bbox": "tight",
    "font.size": 10, "axes.titlesize": 10.5, "axes.labelsize": 10,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK2, "ytick.color": INK2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 1.6, "lines.markersize": 5,
    "legend.frameon": False, "legend.fontsize": 9,
    "axes.prop_cycle": matplotlib.cycler(color=C),
})
