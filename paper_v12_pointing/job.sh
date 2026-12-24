#!/bin/bash
set -eu
umask 077
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=$PWD/private:$PWD
exec systemd-run --user --scope -q -p MemoryMax="$CAP" -p CPUQuota="${SLURM_CPUS_PER_TASK}00%" bash -ec '
lim=$(cat /sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup)/memory.max)
echo "$lim"
test "$lim" != max
/usr/bin/time -v python -u "$@"
' _ "$@"
