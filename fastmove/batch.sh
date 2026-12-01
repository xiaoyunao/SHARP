#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
: "${FASTMOVE_PYTHON:=/home/smtpipeline/Softwares/miniconda3/bin/python}"
which_step=$1
run=$2
night_file=$3
night=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$night_file")
[[ $night =~ ^[0-9]{8}$ ]] || { echo "night missing or invalid" >&2; exit 2; }
if [[ $which_step == screen ]]; then
    exec "$FASTMOVE_PYTHON" orbit_screen.py screen "$run/inventory" "$run/screen" inputs inputs/de432s.bsp --iers inputs/iers.all --nights "$night"
fi
if [[ $which_step == image ]]; then
    exec systemd-run --user --scope --quiet -p MemoryMax=4G -p MemorySwapMax=0 "$FASTMOVE_PYTHON" analyze.py "$run/inventory" "$run/exact" "$run/products" --nights "$night"
fi
echo "unknown fastmove step $which_step" >&2
exit 2
