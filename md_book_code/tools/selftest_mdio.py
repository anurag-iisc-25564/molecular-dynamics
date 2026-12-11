"""
selftest_mdio.py - check the file readers in mdio.py on small sample files
written in exactly the formats that LAMMPS and GROMACS use.

Run:  python selftest_mdio.py      (prints 'all readers OK')
"""
import os
import tempfile
import numpy as np
import mdio

LOG = """LAMMPS (30 Sep 2026)
Lattice spacing in x,y,z = 1.6795962 1.6795962 1.6795962
Created 500 atoms
Per MPI rank memory allocation (min/avg/max) = 3.152 | 3.152 | 3.152 Mbytes
   Step          Temp          E_pair         E_mol          TotEng         Press
         0   3             -6.7733681      0             -2.2823681     -3.7077825
        50   1.745826      -4.902162       0             -2.2886602      5.2683101
WARNING: Some warning text that should be skipped (src/thermo.cpp:123)
       100   1.622306      -4.7161252      0             -2.2875326      5.8268835
Loop time of 0.0412 on 1 procs for 100 steps with 500 atoms

Performance: 1048576.000 tau/day, 2427.259 timesteps/s, 1.214 Matom-step/s
   Step          Temp          PotEng
       100   1.622306      -4.7161252
       200   1.5           -4.7
Loop time of 0.04 on 1 procs for 100 steps with 500 atoms
"""

AVE_SCALAR = """# Time-averaged data for fix avg
# TimeStep v_T v_U v_P
1000 0.851 -5.51 0.03
2000 0.852 -5.52 0.02
"""

AVE_VECTOR = """# Time-averaged data for fix rdf
# TimeStep Number-of-rows
# Row c_myRDF[1] c_myRDF[2] c_myRDF[3]
10000 3
1 0.01 0 0
2 0.03 0 0
3 0.05 0.5 0.001
20000 3
1 0.01 0 0
2 0.03 1.5 0.002
3 0.05 2.5 0.004
"""

DUMP = """ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
0.0000000000000000e+00 8.3979808000000005e+00
0.0000000000000000e+00 8.3979808000000005e+00
0.0000000000000000e+00 8.3979808000000005e+00
ITEM: ATOMS id type x y z vx vy vz
1 1 0 0 0 0.1 0.2 0.3
2 1 0.839798 0.839798 0 -0.1 -0.2 -0.3
ITEM: TIMESTEP
50
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
0.0000000000000000e+00 8.3979808000000005e+00
0.0000000000000000e+00 8.3979808000000005e+00
0.0000000000000000e+00 8.3979808000000005e+00
ITEM: ATOMS id type x y z vx vy vz
1 1 0.1 0.1 0.1 0.1 0.2 0.3
2 1 0.9 0.9 0.1 -0.1 -0.2 -0.3
"""

XVG = """# This file was created Fri Dec  4 17:00:00 2026
# Created by:
#                      :-) GROMACS - gmx energy, 2026.1 (-:
@    title "GROMACS Energies"
@    xaxis  label "Time (ps)"
@    yaxis  label "(kJ/mol), (bar)"
@TYPE xy
@ view 0.15, 0.15, 0.75, 0.85
@ legend on
@ legend box on
@ legend loose
@ legend 0.78, 0.8
@ legend length 2
@ s0 legend "Potential"
@ s1 legend "Pressure"
    0.000000  -36523.640625  12.5
    1.000000  -36612.402344  -3.1
"""

with tempfile.TemporaryDirectory() as tmp:
    def put(name, text):
        path = os.path.join(tmp, name)
        with open(path, "w") as f:
            f.write(text)
        return path

    runs = mdio.read_lammps_log(put("log.lammps", LOG))
    assert len(runs) == 2 and list(runs[0]["Step"]) == [0, 50, 100]
    assert abs(runs[0]["E_pair"][0] + 6.7733681) < 1e-9 and len(runs[1]["PotEng"]) == 2

    avg = mdio.read_ave_time(put("averages.dat", AVE_SCALAR))
    assert list(avg["TimeStep"]) == [1000, 2000] and abs(avg["v_U"][1] + 5.52) < 1e-12

    step, rdf = mdio.read_ave_time(put("rdf.dat", AVE_VECTOR))
    assert step == 20000 and rdf.shape == (3, 4) and rdf[2, 2] == 2.5

    frames = mdio.read_lammps_dump(put("melt.lammpstrj", DUMP))
    assert len(frames) == 2 and frames[1]["step"] == 50 and frames[1]["x"][1] == 0.9
    assert abs(frames[0]["box"][0, 1] - 8.3979808) < 1e-6

    data, legends = mdio.read_xvg(put("energy.xvg", XVG))
    assert data.shape == (2, 3) and legends == ["Potential", "Pressure"]

print("all readers OK")
