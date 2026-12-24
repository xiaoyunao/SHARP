#!/bin/bash
set -euo pipefail
# Start after all catalogs, L1 stamps and injections are materialized.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR=$PWD/private/mpl
run() {
    python -u "$1.py" > "private/$1.log" 2>&1 || { tail -25 "private/$1.log";return 1; }
    echo "done $1 $(date)"
}
run model
run repeat & a=$!
run dense & b=$!
run replay & c=$!
run depthstats & e=$!
wait "$a"
wait "$b"
run reliability
run flats
run fieldtests
run missed
run matched
run channels
run target
run inspect_stamps
run competition & q=$!
wait "$c"
wait "$e"
run exposure
run transition
wait "$q"
run sensitivity
run inject
run figures
python protocol.py --record
