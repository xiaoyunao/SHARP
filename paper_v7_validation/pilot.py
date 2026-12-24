"""Smoke test in isolated scratch. Does not set the calibration or save fits."""

from competition import *
from model import *
from target import apply_all

p = apply_all(pd.read_parquet("private/epochs.parquet"), json.load(open("tables/model.json")))
for k in candidates:
    d, s = input_data(k, p[p.number == k], "F")
    print(k, reduced(k, d, "F", s)[1])
import inject

inject.read = lambda k: p[p.number == k]
Path("private/sim").mkdir(exist_ok=True)
for k in candidates:
    for case in ["short", "long", "harmonic", "null"]:
        inject.process((k, case, 0, 1))
