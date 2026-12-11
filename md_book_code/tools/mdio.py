"""
mdio.py - read the text files that LAMMPS and GROMACS write.

    read_lammps_log(file)     thermo tables from log.lammps   -> list of dicts
    read_ave_time(file)       output of LAMMPS 'fix ave/time'  -> dict or (step, table)
    read_lammps_dump(file)    LAMMPS 'dump custom' trajectory  -> list of frames
    read_xvg(file)            GROMACS .xvg plot files           -> (data, legends)

Only NumPy is needed. Copy this file next to your script, or add the tools
folder to your path:   import sys; sys.path.append("../../tools")
"""
import numpy as np


# ---------------------------------------------------------------- LAMMPS log
def read_lammps_log(filename):
    """Return one dict per 'run' block: {"Step": array, "Temp": array, ...}."""
    runs, header, rows = [], None, []
    with open(filename) as f:
        for line in f:
            words = line.split()
            if not words:
                continue
            if words[0] == "Step":                    # start of a thermo table
                header, rows = words, []
                continue
            if header is not None:
                if words[0] == "Loop" or words[0] == "ERROR":   # end of the table
                    runs.append({k: np.array(c) for k, c in zip(header, zip(*rows))})
                    header = None
                    continue
                try:                                   # a row of numbers?
                    values = [float(w) for w in words]
                except ValueError:
                    continue                           # WARNING lines etc.
                if len(values) == len(header):
                    rows.append(values)
    if header is not None and rows:                    # run that did not finish
        runs.append({k: np.array(c) for k, c in zip(header, zip(*rows))})
    return runs


# ---------------------------------------------------------------- fix ave/time
def read_ave_time(filename):
    """Read a 'fix ave/time' file.

    Scalar mode -> dict of column arrays, e.g. {"TimeStep": ..., "v_T": ...}
    Vector mode -> (last_timestep, 2D array of the last block), e.g. an RDF.
    """
    comments, lines = [], []
    with open(filename) as f:
        for line in f:
            (comments if line.startswith("#") else lines).append(line)
    names = comments[-1].lstrip("#").split()
    if names[0] == "TimeStep":                        # scalar mode
        data = np.loadtxt(lines, ndmin=2)
        return {name: data[:, k] for k, name in enumerate(names)}
    # vector mode: blocks that start with "timestep nrows"
    i, last = 0, None
    while i < len(lines):
        step, nrows = (int(w) for w in lines[i].split()[:2])
        block = np.loadtxt(lines[i + 1:i + 1 + nrows], ndmin=2)
        last = (step, block)
        i += 1 + nrows
    return last


# ---------------------------------------------------------------- dump custom
def read_lammps_dump(filename):
    """Return a list of frames. Each frame is a dict with keys
    'step', 'box' (3 x 2 array of lo/hi) and one array per atom column."""
    frames = []
    with open(filename) as f:
        while True:
            line = f.readline()
            if not line:
                break
            if not line.startswith("ITEM: TIMESTEP"):
                continue
            step = int(f.readline())
            f.readline()                               # ITEM: NUMBER OF ATOMS
            n = int(f.readline())
            f.readline()                               # ITEM: BOX BOUNDS ...
            box = np.array([[float(w) for w in f.readline().split()[:2]]
                            for _ in range(3)])
            columns = f.readline().split()[2:]         # ITEM: ATOMS id type x ...
            table = np.loadtxt([f.readline() for _ in range(n)], ndmin=2)
            frame = {"step": step, "box": box}
            for k, name in enumerate(columns):
                frame[name] = table[:, k]
            frames.append(frame)
    return frames


# ---------------------------------------------------------------- GROMACS xvg
def read_xvg(filename):
    """Return (data, legends). data[:, 0] is usually time; legends name the
    other columns when GROMACS wrote them (lines like '@ s0 legend "..."')."""
    rows, legends = [], []
    with open(filename) as f:
        for line in f:
            if line.startswith("#"):
                continue
            if line.startswith("@"):
                if "legend \"" in line and line.split()[1].startswith("s"):
                    legends.append(line.split('"')[1])
                continue
            if line.strip() and not line.startswith("&"):
                rows.append([float(w) for w in line.split()])
    return np.array(rows), legends
