"""Read one verified track and nearby stationary source on a common L1 grid."""

from pathlib import Path
import os, sys, hashlib, numpy as np, pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u

sys.path.insert(0, os.environ["P"])
from heliolincrr.pointing_check import Night, COLUMNS

n = "20260902"
key = "654f61430582a5f40a655c430b088e326732ed2bc696272c464ba58772a71633"
q = pd.read_csv("base/profiles.csv").set_index("member_hash").loc[key]
assert q.stage == "pointing" and q.linked and q.night == int(n)
a = dict(np.load(Path(os.environ["A"]) / "cache" / f"{n}.npz"))
for lab in np.unique(a["utrk_sub"]):
    j = np.flatnonzero(a["utrk_sub"] == lab)
    j = j[np.argsort(a["umjd"][j])]
    fs = a["ucatalog_name"][j].astype(str)
    members = sorted(f + ":" + str(int(i)) for f, i in zip(fs, a["uobjID"][j]))
    if hashlib.sha256((n + "|" + "|".join(members)).encode()).hexdigest() == key:
        break
else:
    raise ValueError(key)
assert len(j) == 3 and (a["ulinkage_id"][j] == 731).all()
ledger = pd.read_csv("base/ledger.csv.gz", low_memory=False)
sub = ledger[ledger.night == int(n)].copy()
sub.index = sub.file_name.str.replace(".fits", "_cat.fits.gz", regex=False)
obs = a["obs"]
allowed = np.isin(a["frames"], sub.index)
obs = obs[allowed[obs[:, 0].astype(int)]]
import csv

for date, f, i in csv.reader(open("private/block.csv")):
    if date == n:
        obs = obs[(a["frames"][obs[:, 0].astype(int)] != f) | (obs[:, 1] != int(i))]
model = Night(a["frames"], a["meta"], obs)
v = np.column_stack([a["u" + c][j] for c in COLUMNS[:-1]] + [np.zeros(len(j))])
result = model.evaluate(fs, v)
print(fs, result)
assert (
    result["status"] == "likely"
    and result["extra"] == 5
    and result["pointing_arcsec"] == q.pointing_arcsec
)
root = Path("/processed1") / n
mid = fits.getdata(root / "L2" / fs[1], 1)
star = mid[mid["objID"] == 3007][0]
coord = SkyCoord(star["RA_Win"] * u.deg, star["DEC_Win"] * u.deg)
images = []
rows = []
x0, y0, side = 6698, 1703, 109
for k, f in enumerate(fs):
    t, h = fits.getdata(root / "L2" / f, 1, header=True)
    ghost = t[t["objID"] == v[k, 0]][0]
    assert (
        abs(ghost["X_Win"] - v[k, 1]) < 0.001 and abs(ghost["Y_Win"] - v[k, 2]) < 0.001
    )
    w = WCS(h, naxis=2)
    px, py = w.all_world2pix(coord.ra.deg, coord.dec.deg, 1)
    stars = SkyCoord(t["RA_Win"] * u.deg, t["DEC_Win"] * u.deg)
    sep = coord.separation(stars).arcsec
    s = t[sep.argmin()]
    print("star", s["objID"], s["X_Win"], s["Y_Win"], s["Mag_PSF"], px, py, sep.min())
    assert sep.min() < 1
    im = root / "L1" / f.replace("_cat", "")
    img = fits.getdata(im, 1)[y0 - 1 : y0 - 1 + side, x0 - 1 : x0 - 1 + side].astype(
        float
    )
    images.append(img)
    r = sub.loc[f]
    assert abs(a["umjd"][j[k]] - h["MJD"]) < 0.000001
    rows.append(
        dict(
            member_hash=key,
            track=lab,
            linkage=731,
            catalog=f,
            mid_utc=r.mid_utc,
            archive_mjd=h["MJD"],
            ghost_id=int(v[k, 0]),
            gx=v[k, 1],
            gy=v[k, 2],
            gra=v[k, 3],
            gdec=v[k, 4],
            star_id=int(s["objID"]),
            sx=s["X_Win"],
            sy=s["Y_Win"],
            sra=s["RA_Win"],
            sdec=s["DEC_Win"],
            wx=float(px),
            wy=float(py),
            scale=3600 * abs(np.linalg.det(w.pixel_scale_matrix)) ** 0.5,
        )
    )
b = pd.DataFrame(rows)
for key in ["gx", "gy", "sx", "sy", "wx", "wy"]:
    b["d" + key] = b[key] - b[key].iloc[1]
assert np.all((b.dgx * b.dsx + b.dgy * b.dsy).values[[0, 2]] < 0)
print(
    b[["mid_utc", "scale", "dgx", "dgy", "dsx", "dsy", "dwx", "dwy"]].to_string(
        index=False
    )
)
b.to_csv("tables/triplet.csv", index=False)
np.savez(
    "private/triplet.npz",
    images=images,
    extent=[x0 - 0.5, x0 + side - 0.5, y0 - 0.5, y0 + side - 0.5],
)
