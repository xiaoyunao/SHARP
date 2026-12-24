"""Verify uniqueness even across file boundaries by source-ID prefix partition."""

import sys
import numpy as np, pandas as pd
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from match import duplicates


def partition(k):
    p = Path("private/ids") / str(k)
    p.mkdir(exist_ok=True, parents=True)
    chunks = {}
    for i in range(k * 128, (k + 1) * 128):
        a = np.load(f"private/tiles/{i}.npy", mmap_mode="r")["id"].copy()
        if i in duplicates:
            a = np.unique(a)
        for j in np.unique(a >> 56):
            chunks.setdefault(j, []).append(a[(a >> 56) == j])
    for j, g in chunks.items():
        np.concatenate(g).tofile(p / str(j))


def unique(k):
    a = np.concatenate(
        [np.fromfile(f, dtype="i8") for f in Path("private/ids").glob("*/" + str(k))]
    )
    a.sort()
    return k, len(a), len(a) - np.sum(a[:-1] == a[1:])


with ProcessPoolExecutor(2) as pool:
    if "--resume" not in sys.argv:
        list(pool.map(partition, range(96)))
    z = pd.DataFrame(
        pool.map(
            unique, sorted({int(f.name) for f in Path("private/ids").glob("*/*")})
        ),
        columns=["prefix", "N", "distinct"],
    )
    z.to_csv("tables/global_ids.csv", index=False)
    print(z.sum())
    assert z.N.sum() == z.distinct.sum() == 1811709771
