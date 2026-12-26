#!/bin/bash
#SBATCH --partition=smt
#SBATCH --nodelist=smtgpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=01:00:00
set -eu
umask 077
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 ARROW_NUM_THREADS=1
exec systemd-run --user --scope -q -p MemoryMax=6G -p CPUQuota=400% bash -ec '
cat /sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup)/memory.max
test $(cat /sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup)/memory.max) = 6442450944
/usr/bin/time -v python -u run.py
'
