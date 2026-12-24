#!/bin/bash
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd plot
"${PY39:-python}" draw_coverage.py
export PYTHONPATH="${MPL310:-../private/pkg}"
python -c 'import matplotlib as m;assert m.__version__=="3.10.1";import matplotlib.font_manager as f;print(f.findfont("Times New Roman",fallback_to_default=False))'
python draw_quality.py
python plot_fig07.py fig07_objects_orbits_revisits.csv.gz ../manuscript/figures/annual/fig06_orbits.pdf
python figures.py
python draw_periods.py
cd ..
PYTHONPATH="${MPL310:-private/pkg}" python panels.py
