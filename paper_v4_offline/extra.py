import os, numpy as np, pandas as pd
from pathlib import Path
from astropy.time import Time
from astropy.coordinates import angular_separation
from targeted_observing.extra_ephemeris import (
    satellites,
    comet_elements,
    comets,
    setup_iers,
)
from known_asteroid.field_angles import verify_angles
from datetime import datetime

verify_angles(angular_separation)
p = Path(os.environ["P"])
setup_iers(p / "targeted_observing/cache/iers_current.all")
a = pd.read_csv("private/ledger.csv")
t = Time(a.mid.to_numpy(), format="mjd")
names, ra, de = satellites("private/sats/satellites.npz", t)
cn, epochs, e = comet_elements(p / "v2/runtime/extra_references/Soft00Cmt.txt")
data = []


def collect(ix, names, r, d, kind):
    for k in range(0, len(ix), 2000):
        sl = slice(k, k + 2000)
        g = a.iloc[ix[sl]]
        sep = np.rad2deg(
            angular_separation(
                np.deg2rad(g.center_ra.to_numpy()[:, None]),
                np.deg2rad(g.center_dec.to_numpy()[:, None]),
                np.deg2rad(r[sl]),
                np.deg2rad(d[sl]),
            )
        )
        assert np.isfinite(sep).all()
        for i, j in zip(*np.where(sep < 2.2)):
            data.append((ix[k + i], kind, names[j], r[k + i, j], d[k + i, j]))


collect(np.arange(len(a)), names, ra, de, "satellite")
a["current_comets"] = 0
for epoch in set(epochs) - {""}:
    ix = np.where(abs(t.mjd - Time(datetime.strptime(epoch, "%Y%m%d")).mjd) <= 14)[0]
    if len(ix):
        ok = np.array(epochs) == epoch
        a.loc[ix, "current_comets"] += ok.sum()
        collect(
            ix,
            np.array(cn)[ok],
            *comets(tuple(v[ok] for v in e), t[ix], p / "known_asteroid/de432s.bsp"),
            "comet"
        )
a[["current_comets"]].to_csv("private/valid.csv", index=False)
b = pd.DataFrame(data, columns=["ix", "kind", "name", "ra", "dec"])
print(len(names), len(b), b.kind.value_counts())
b.to_csv("private/cones.csv", index=False)
