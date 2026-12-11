#!/bin/bash
# job_gromacs.slurm - Chapter 22: run GROMACS on a cluster with Slurm.
# Submit with:  sbatch job_gromacs.slurm
#SBATCH --job-name=lysozyme
#SBATCH --nodes=1
#SBATCH --ntasks=1                 # one thread-MPI rank ...
#SBATCH --cpus-per-task=16         # ... with 16 OpenMP threads
#SBATCH --gres=gpu:1               # remove this line if there is no GPU
#SBATCH --time=24:00:00

module load gromacs                # name differs between clusters: 'module avail gromacs'

# -maxh: stop cleanly (and write a checkpoint) before the time limit
# -cpi:  if md.cpt exists, continue from it; otherwise start fresh
gmx mdrun -deffnm md -ntmpi 1 -ntomp $SLURM_CPUS_PER_TASK \
          -nb gpu -pme gpu -update gpu \
          -maxh 23.5 -cpi md.cpt
