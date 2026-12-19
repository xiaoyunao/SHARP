"""Isolated, faint W references from one exposure per accessible night. No reference-star IDs saved."""

from pathlib import Path
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree
from astropy.io import fits
from astropy.time import Time
import healpy as hp


def xyz(a, d):
    a, d = np.deg2rad(a), np.deg2rad(d)
    return (
        np.array([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)]).T
        * 206264.806247
    )


out = []
for row in (
    pd.read_csv("photo_fields.csv", dtype={"night": str})
    .drop_duplicates("night")
    .itertuples()
):
    path = Path("/data/processed/2025") / row.night / "L2" / row.source_file
    h = fits.getheader(path, 1)
    ra = h["CEN_RA"]
    dec = h["CEN_DEC"]
    lst = []
    for i in hp.query_disc(
        32, hp.ang2vec(ra, dec, lonlat=True), np.radians(2.2), inclusive=True
    ):
        cat = fits.getdata(f"/pipeline/ref/healpix/healpix-{i:05}.fits")
        mask = (
            (cat["phot_g_mean_mag"] > 16.5)
            & (cat["phot_g_mean_mag"] < 20.5)
            & (abs(cat["dec"] - dec) < 2.3)
        )
        lst.append(
            np.array(
                [
                    cat[k][mask]
                    for k in ["ra", "dec", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp"]
                ]
            ).T
        )
    g = np.concatenate(lst)
    a, d, u, v, G, color = g[np.isfinite(g).all(axis=1)].T
    dt = Time(h["MJD"], format="mjd").jyear - 2016
    a += dt * u / 3.6e6 / np.cos(np.deg2rad(d))
    d += dt * v / 3.6e6
    z = color - 0.340674898
    W = (
        G
        + 0.1136777774
        + np.polyval([-0.03971196, 0.19464851, -0.11042587, -0.03542586], z)
    )
    use = (z > 0.5) & (z < 2.5) & (W > 18.05) & (W < 19)
    a, d, W, color = [x[use] for x in (a, d, W, color)]
    t = fits.getdata(path)
    t = t[np.isfinite(t["RA_Win"] + t["DEC_Win"])]
    c = xyz(t["RA_Win"], t["DEC_Win"])
    tree = cKDTree(c)
    dist, idx = tree.query(xyz(a, d), k=2)
    j = idx[:, 0]
    ok = (
        (dist[:, 0] < 1)
        & (dist[:, 1] > 10)
        & (t["Flag"][j] == 0)
        & (t["Class_ANN"][j] > 0.8)
        & (np.bincount(j, weights=dist[:, 0] < 1)[j] == 1)
    )
    k = j[ok]
    out.append(
        pd.DataFrame(
            dict(
                night=row.night,
                channel=(t["X_Win"][k] // 1152 + 8 * (t["Y_Win"][k] > 4616)).astype(int)
                + 1,
                W=W[ok],
                color=color[ok],
                dm=t["Mag_Aper4"][k] - W[ok],
                dx=(t["RA_Win"][k] - a[ok]) * np.cos(np.deg2rad(d[ok])) * 3600,
                dy=(t["DEC_Win"][k] - d[ok]) * 3600,
            )
        )
    )
    print(row.night, len(k))
pd.concat(out).to_parquet("gaia.parquet")
