#!/bin/bash
set -eu
export PYTHONPATH="$P" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
systemd-run --user --scope -q -p MemoryMax=6G -p CPUQuota=500% bash -c 'cat /sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup)/memory.max; /usr/bin/time -v "$PY" -u "$@"' _ "$@"
