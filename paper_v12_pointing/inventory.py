"""Read nightly exports independently of any candidate status."""

import os, sys, json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
import numpy as np
import pandas as pd
from astropy.io import fits

root = Path(os.environ["H"])
archive = Path(os.environ["ARCH"])


def base(n):
    return archive / ("2025" if n.startswith("2025") else "")


def ledger():
    t = pd.read_csv(
        "exposure_ledger.csv.gz",
        usecols="night file_name quality exposure_key mid_utc noon_night standard_mode expreq filter_reconciled".split(),
        dtype={"night": str},
    )
    t = t[t.quality].copy()
    time = pd.to_datetime(t.mid_utc, utc=True, format="ISO8601")
    t["phys"] = (time - pd.Timedelta("4h")).dt.strftime("%Y%m%d")
    assert (t.phys.astype(int) == t.noon_night).all() and t.phys.between(
        "20251115", "20261114"
    ).all()
    assert (
        t.standard_mode.all()
        and (t.expreq == 30).all()
        and (t.filter_reconciled == "W").all()
    )
    assert len(t) == t.exposure_key.nunique() == 53398 and t.phys.nunique() == 168
    t["catalog"] = t.file_name.str.replace(".fits", "_cat.fits.gz", regex=False)
    assert not t.duplicated(["night", "catalog"]).any()
    return t


def data(p):
    return fits.getdata(p, 1)


def files(n):
    p = root / n
    d = p / "rr_links"
    return (
        p / "tracklets_linreproj" / f"tracklets_{n}_ALL.fits",
        d / "linkage_members.fits",
        d / "links_tracklets.fits",
        d / "link_edges.fits",
        d / "orbit_confirm/orbit_links.fits",
    )


def tasks(arg):
    n, good = arg
    t, m, l, e, o = files(n)
    if not all(p.is_file() for p in (t, m, l, e)):
        return [], (n, len(good), "missing")
    t, m = data(t), data(m)
    keep = np.isin(t["tracklet_id"], np.unique(m["tracklet_id"]))
    out = defaultdict(set)
    if keep.any():
        sub = t[keep]
        for j in "12":
            for f, i in zip(sub["file" + j], sub["objID" + j]):
                name = os.path.basename(f)
                if name in good:
                    out[name].add(int(i))
    return [(n, str(f), sorted(ids)) for f, ids in out.items()], (
        n,
        len(good),
        len(out),
        sum(map(len, out.values())),
        len(m),
        len(t),
    )


if __name__ == "__main__":
    l = ledger()
    l.to_csv("private/index.csv", index=False)
    with ProcessPoolExecutor(6) as pool:
        jobs = []
        for rows, info in pool.map(
            tasks, [(n, set(a.catalog)) for n, a in l.groupby("night")]
        ):
            print(*info)
            jobs.extend(rows)
    print("frames, points", len(jobs), sum(len(z) for n, f, z in jobs))
    jobs.sort(key=lambda a: (a[0] != "20260902", a[0], a[1]))
    Path("private/jobs.json").write_text(json.dumps(jobs))
