"""Grouped blind displacements on the first, quartile, median and last exposure per night."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS
import pandas as pd, numpy as np
from match import cKDTree, vectors, RAD


def run(item):
    n, l = item
    root = Path("/processed1/2025" if n.startswith("2025") else "/processed1") / n
    f = root / "L4" / f"{n}_all_asteroids.fits"
    if not f.exists():
        return [], [(n, "missing", 0, 0, 0, 0)]
    a = fits.getdata(f, 1)
    files = a["source_file"].astype(str)
    audit = []
    matches = []
    for r in l.itertuples():
        fn = r.file_name.replace(".fits", "_cat.fits.gz")
        b = a[files == fn]
        if not len(b):
            continue
        t, h = fits.getdata(root / "L2" / fn, 1, header=True)
        w = WCS(h, naxis=2)
        x, y = t["RA_Win"].astype(float), t["DEC_Win"].astype(float)
        good = np.isfinite(x + y)
        x, y = x[good], y[good]
        tree = cKDTree(vectors(x, y))
        for step in [0, -60, -30, 30, 60]:
            dec = b["dec"].astype(float)
            ra = (b["ra"] + step / 3600 / np.cos(np.radians(dec))) % 360
            u, v = w.all_world2pix(ra, dec, 1)
            inside = (u >= 1) & (u <= 9216) & (v >= 1) & (v <= 9232)
            sep, j = tree.query(vectors(ra[inside], dec[inside]))
            j = j[sep * RAD <= 1]
            audit.append((n, r.eid, step, len(b), inside.sum(), len(j)))
            if len(j):
                matches.append(
                    pd.DataFrame(
                        dict(
                            night=n,
                            eid=r.eid,
                            offset=step,
                            utc=r.mjd,
                            obs_ra_win_deg=x[j],
                            obs_dec_win_deg=y[j],
                        )
                    )
                )
    return matches, audit


if __name__ == "__main__":
    l = pd.read_csv("base/ledger.csv.gz", dtype={"night": str}).sort_values("mjd")
    groups = [
        (n, g.iloc[np.unique(np.rint(np.linspace(0, len(g) - 1, 5)).astype(int))])
        for n, g in l.groupby("night")
    ]
    with ProcessPoolExecutor(8) as pool:
        out = list(pool.map(run, groups))
    q = pd.DataFrame(
        [x for _, a in out for x in a],
        columns="night eid offset original inside matches".split(),
    )
    q.to_csv("tables/shift_trials.csv", index=False)
    print(
        q.groupby("offset")[["original", "inside", "matches"]].sum(),
        q.query('eid=="missing"'),
    )
    pd.concat([x for a, _ in out for x in a], ignore_index=True).to_parquet(
        "private/shifted.parquet"
    )
