import numpy as np, os, sys, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path


def count(i):
    a = np.load(f"private/tiles/{i}.npy", mmap_mode="r").view(np.recarray)
    j = np.argsort(a.id)
    same = np.diff(a.id[j]) == 0
    b = a[j[np.r_[True, ~same]]]
    bad = (a[j[1:][same]].view("V48") != a[j[:-1][same]].view("V48")).sum()
    return (
        i,
        len(a),
        len(b),
        int(bad),
        np.isfinite(b.pmra + b.pmdec).sum(),
        int(b.id.min()),
        int(b.id.max()),
    )


with ProcessPoolExecutor(10) as p:
    z = pd.DataFrame(
        p.map(count, range(12288), chunksize=10),
        columns="tile rows unique conflicts motions low high".split(),
    )
    z.to_csv("tables/distinct.csv", index=False)
    print(z.iloc[:, :5].sum(), z[z.rows != z.unique].head())
