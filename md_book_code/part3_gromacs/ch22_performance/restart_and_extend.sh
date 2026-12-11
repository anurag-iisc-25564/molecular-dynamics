#!/bin/bash
# restart_and_extend.sh - Chapter 22: continue a run that stopped, or make it longer.

# (a) the run was killed (power cut, time limit): continue from the checkpoint.
#     GROMACS appends to the existing md.log/md.xtc/md.edr files.
gmx mdrun -deffnm md -cpi md.cpt

# (b) the run finished but you want 1000 ps more:
gmx convert-tpr -s md.tpr -extend 1000 -o md_longer.tpr
gmx mdrun -s md_longer.tpr -deffnm md -cpi md.cpt

# (c) LAMMPS: write a restart file at the end of an input script ...
#        write_restart  final.restart
#     ... and in a new input script start from it:
#        read_restart   final.restart
