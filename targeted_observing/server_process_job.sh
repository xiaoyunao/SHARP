#!/usr/bin/env bash
set -euo pipefail
BASE_DIR="${SMT_BASE_DIR:-/pipeline/xiaoyunao}"
cd "${BASE_DIR}"
export PYTHONPATH="${BASE_DIR}${PYTHONPATH:+:${PYTHONPATH}}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
command=(/home/smtpipeline/Softwares/miniconda3/bin/python -u -m targeted_observing.server_pipeline --night "$1" "${@:2}")
if [[ -n "${SHARP_MEMORY_GIB:-}" ]]; then
    export XDG_RUNTIME_DIR="/run/user/$(id -u)"
    export DBUS_SESSION_BUS_ADDRESS="unix:path=$XDG_RUNTIME_DIR/bus"
    exec systemd-run --user --scope --quiet -p "MemoryMax=${SHARP_MEMORY_GIB}G" "${command[@]}"
fi
exec "${command[@]}"
