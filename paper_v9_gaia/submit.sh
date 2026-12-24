#!/bin/bash
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR=$PWD/private/mpl
systemd-run --user --scope -q -p MemoryMax="$CAP" -p CPUQuota="${SLURM_CPUS_PER_TASK}00%" bash -c 'cat /sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup)/memory.max; /usr/bin/time -v python -u "$@"' _ "$@"
