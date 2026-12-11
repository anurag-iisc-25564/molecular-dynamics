#!/bin/bash
# benchmark_gromacs.sh - Chapter 22: find the fastest way to run md.tpr
# on YOUR computer. Each test runs 10000 steps and reports ns/day.
set -e
TPR=${1:-md.tpr}
for ntomp in 1 2 4 8; do
    gmx mdrun -s $TPR -deffnm bench_omp$ntomp -nsteps 10000 -resethway \
              -noconfout -ntmpi 1 -ntomp $ntomp > /dev/null 2>&1
    echo "ntomp=$ntomp : $(grep Performance bench_omp$ntomp.log)"
done
rm -f bench_omp*.edr bench_omp*.cpt bench_omp*.xtc bench_omp*.trr
