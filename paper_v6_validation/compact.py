import pandas as pd, numpy as np
from pathlib import Path
from collections import Counter
from astropy.coordinates import angular_separation

a = pd.read_csv("ledger.csv")
hist = []
rows = []
counts = Counter()
for path in sorted(Path("pairs").glob("*.parquet")):
    d = pd.read_parquet(path)
    counts.update(d.cls)
    # Fixed star hash and class-dependent fraction. The sparse overlap strata are retained.
    d = d[(d["hash"] < np.where(d.cls.isin(["field", "both"]), 900000, 120000))]
    if len(d):
        rows.append(d)
b = pd.concat(rows, ignore_index=True)
print(counts, len(b), b.cls.value_counts())
b.to_parquet("private/pairs.parquet", index=False)
