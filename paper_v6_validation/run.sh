#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p private
case "${1:-check}" in
 check) python3 validate.py "${2:-tables}" ;;
 prep)
  python3 sample.py
  python3 schedules.py
  python3 trials.py frozen
  ;;
 rebuild|finish)
  out=${2:-tables}
  mkdir "$out"
  if [ "$1" = rebuild ]; then bash run.sh prep; fi
  python3 precision.py "$out"
  python3 gls_test.py
  if [ "${WORKERS:-1}" -ge 4 ]; then
    WORKERS=$((WORKERS / 2)) python3 trials.py empirical &
    pid=$!
    WORKERS=$((WORKERS / 2)) python3 inject.py
    wait "$pid"
  else
    python3 trials.py empirical
    python3 inject.py
  fi
  for product in empirical.csv sim.csv design.csv; do
    test "private/$product" -nt private/model.json
  done
  python3 response.py "$out"
  python3 seven.py "$out"
  python3 summarize.py "$out"
  cp private/positions.csv "$out/"
  python3 derived.py "$out"
  python3 figures.py "$out"
  python3 validate.py "$out"
  ;;
 station)
  : "${ARCH:?}" "${A:?}" "${P:?}" "${GAIA:?}" "${PY:?}" "${CAP:?}" "${SLURM_CPUS_PER_TASK:?}"
  case "$2" in
   stars) bash station.sh catalogs.py "$SLURM_CPUS_PER_TASK" ;;
   match)
    bash station.sh gaia.py make
    bash station.sh pair_stars.py
    bash station.sh compact.py
    bash station.sh parent.py run ;;
   images) bash station.sh depth.py "$SLURM_CPUS_PER_TASK" "${3:-168}" ;;
   profiles) bash station.sh ghosts.py; bash station.sh positions.py ;;
   *) exit 2 ;;
  esac ;;
 *) exit 2 ;;
esac
