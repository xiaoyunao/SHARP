import pandas as pd, numpy as np, csv
from astropy.io import fits
from astropy.coordinates import angular_separation
from blind import path, block

a = pd.read_csv("private/ledger.csv", dtype={"night": str})
b = pd.read_csv("private/cones.csv")
rows = []
for i, g in b.groupby("ix"):
    r = a.loc[i]
    n = r.night
    f = r.file_name.split(".fits")[0] + "_cat.fits.gz"
    with fits.open(path(n) / "L2" / f, memmap=False) as h:
        t = h[1].data
        ok = (t["Flag"] == 0) & ~np.isin(t["objID"], list(block[n, f]))
        x, y = np.deg2rad(t["RA_Win"][ok]), np.deg2rad(t["DEC_Win"][ok])
        for s in g.itertuples():
            sep = (
                np.rad2deg(angular_separation(x, y, *np.deg2rad([s.ra, s.dec]))) * 3600
            )
            m = np.where(sep < 1.5)[0]
            if len(m) == 1:
                rows.append(
                    (int(r.noon_night), s.name, f + ":" + str(t["objID"][ok][m[0]]))
                )
d = pd.DataFrame(rows, columns=["night", "name", "member"])
d["confirmed"] = d.groupby(["night", "name"]).member.transform("size") >= 3
d.to_csv("private/moons.csv", index=False)
print(len(d), d.confirmed.sum())
