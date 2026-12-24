"""Exact nearest at the exposure midpoint. Bounds include PM across tile edges."""

import sys, os, hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd, healpy as hp
from scipy.spatial import cKDTree
from parent import sha, eligible
from astropy.time import Time

RAD = 206264.80624709636


def duplicate_tiles():
    z = pd.read_csv("tables/distinct.csv")
    return set(z.tile[z.rows != z.unique])


duplicates = duplicate_tiles() if Path("tables/distinct.csv").exists() else set()


def vectors(ra, de):
    r, d = np.deg2rad([ra, de])
    c, s = np.cos, np.sin
    return np.c_[c(r) * c(d), s(r) * c(d), s(d)]


def advance(a, t):
    r, d = np.deg2rad([a.ra, a.dec])
    c, s = np.cos, np.sin
    w = np.isfinite(a.pmra + a.pmdec)
    x = np.where(w, a.pmra, 0) * t / (RAD * 1000)
    y = np.where(w, a.pmdec, 0) * t / (RAD * 1000)
    v = np.c_[
        c(r) * (c(d) - y * s(d)) - x * s(r),
        s(r) * (c(d) - y * s(d)) + x * c(r),
        s(d) + y * c(d),
    ]
    return v / np.sqrt(1 + x * x + y * y)[:, None]


def tile(args):
    i, rows, q, t = args
    a = np.load(f"private/tiles/{i}.npy", mmap_mode="r").view(np.recarray)
    if i in duplicates:
        a = a[np.unique(a.id, return_index=True)[1]]
    # The common-epoch tree is only an accelerator. Recompute from 2016 at final epoch.
    tree = cKDTree(advance(a, 10.35))
    dist, j = tree.query(q)
    z = tree.query_ball_point(q, np.minimum(1011 / RAD, dist + 15 / RAD))
    m = np.array([len(u) for u in z])
    k = np.repeat(np.arange(len(m)), m)
    if not len(k):
        return
    j = np.concatenate([v for v in z if len(v)]).astype(int)
    b = a[j]
    sep = 2 * RAD * np.arcsin(np.linalg.norm(advance(b, t[k]) - q[k], axis=1) / 2)
    order = np.lexsort((b.id, sep, k))
    first = np.r_[True, np.diff(k[order]) != 0]
    o = order[first]
    w = np.isfinite(b.pmra[o] + b.pmdec[o])
    ties = np.r_[np.diff(sep[order]) == 0, False] & np.r_[~first[1:], False]
    return pd.DataFrame(
        dict(
            row=rows[k[o]],
            gaia_id=b.id[o],
            sep=sep[o],
            propagated=w,
            source_ring=i,
            pm=np.hypot(b.pmra[o], b.pmdec[o]),
            tie=ties[first],
        )
    )


def match(d):
    a = pd.read_csv("tables/gaia_tiles.csv")
    print(a.sum(), a.max_pm.max())
    assert (
        np.array_equal(a.ring, np.arange(12288))
        and not a.wrong_tile.sum()
        and a.max_pm.max() < 11000
    )
    z = pd.read_csv("tables/distinct.csv")
    assert (
        (a.N.values == z.rows.values).all()
        and z.unique.sum() == 1811709771
        and z.motions.sum() == 1467744818
        and z.conflicts.sum() == 0
    )
    ra, de = d.obs_ra_win_deg.values, d.obs_dec_win_deg.values
    assert np.isfinite(ra + de).all() and np.max(abs(de)) < 90
    v = vectors(ra, de)
    ts, ix = np.unique(d.utc.values, return_inverse=True)
    t = Time(ts, format="mjd", scale="utc").tcb.jyear[ix] - 2016
    assert np.max(abs(t - 10.35)) < 0.65
    # Complete for every neighbour within 1000 arcsec at observing time.
    rings = [hp.query_disc(32, p, 1125 / RAD, inclusive=True, fact=16) for p in v]
    idx = np.repeat(np.arange(len(d)), [len(x) for x in rings])
    g = pd.Series(idx).groupby(np.concatenate(rings))
    print("tiles", len(g), len(idx))
    out = []
    with ProcessPoolExecutor(int(os.getenv("SLURM_CPUS_PER_TASK", 2))) as pool:
        for j, r in enumerate(
            pool.map(tile, ((i, k.values, v[k], t[k]) for i, k in g))
        ):
            if r is not None:
                out.append(r)
            if j % 500 == 0:
                print(j)
    q = pd.concat(out).sort_values(["row", "sep", "gaia_id"])
    q["tie"] |= q.duplicated(["row", "sep"], keep=False)
    q = q.drop_duplicates("row")
    print("coverage", len(q), len(d), q.sep.max())
    assert np.array_equal(q.row, np.arange(len(d)))
    d = d.reset_index(drop=True).join(q.set_index("row"), validate="1:1")
    d["target_ring"] = hp.ang2pix(32, ra, de, lonlat=True)
    d["reason"] = np.where(d.sep <= 1, "Gaia within 1 arcsec", "clear")
    d["keep"] = d.sep > 1
    print(
        "max separation",
        d.sep.max(),
        "ties",
        d.tie.sum(),
        d.groupby(["keep", "propagated"]).size(),
    )
    assert d.sep.max() < 1000 and d.sep.notna().all()
    return d


if __name__ == "__main__":
    if len(sys.argv) > 1:
        d = match(pd.read_parquet("private/shifted.parquet"))
        d.to_parquet("private/shift_match.parquet")
        d.groupby("offset").keep.agg(["size", "sum"]).to_csv("tables/shifted.csv")
    else:
        assert Path("tables/before_cohorts.csv").exists()
        d = match(pd.read_parquet("private/before.parquet"))
        d.to_parquet("private/audit.parquet", index=False)
        c = d[d.keep].copy()
        c.to_parquet("private/clean.parquet", index=False)
        Path("tables/parent.sha256").write_text(
            "".join(
                sha("private/" + f) + "  private/" + f + "\n"
                for f in ["clean.parquet", "audit.parquet"]
            )
            + hashlib.sha256(c.input_row.to_numpy("<i8").tobytes()).hexdigest()
            + "  ordered int64le retained keys\n"
        )
        eligible(c, "after")
