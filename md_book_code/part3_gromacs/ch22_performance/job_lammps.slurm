#!/bin/bash
# job_lammps.slurm - Chapter 22: run LAMMPS with MPI on a cluster.
# Submit with:  sbatch job_lammps.slurm
#SBATCH --job-name=cu_tensile
#SBATCH --nodes=1
#SBATCH --ntasks=16                # 16 MPI ranks (domain decomposition)
#SBATCH --cpus-per-task=1
#SBATCH --time=12:00:00

module load lammps                 # or: conda activate mdbook

srun lmp -in in.cu_tensile -log log.tensile
# hybrid MPI + OpenMP (needs the OPENMP package):
#   export OMP_NUM_THREADS=2
#   srun lmp -sf omp -pk omp 2 -in in.cu_tensile
