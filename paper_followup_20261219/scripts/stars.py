"""Independent triplets on full L2 only. Station scratch. One bright and one dark field per available night."""

from pathlib import Path
import pandas as pd
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree


def xyz(a, d):
    a, d = np.deg2rad(a), np.deg2rad(d)
    return (
        np.c_[np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)] * 206264.806247
    )


def load(root, name):
    tab = fits.getdata(root / "L2" / name)
    x, y = tab["X_Win"], tab["Y_Win"]
    r, d = tab["RA_Win"], tab["DEC_Win"]
    good = np.isfinite(r + d + x + y)
    tab = tab[good]
    coords = xyz(r[good], d[good])
    tree = cKDTree(coords)
    isolated = tree.query(coords, k=2)[0][:, 1] > 10.0
    good = (
        isolated
        & (tab["Flag"] == 0)
        & (tab["Class_ANN"] > 0.8)
        & (tab["MagErr_Aper4"] > 0)
        & (tab["FluxErr_Aper4"] > 0)
    )
    c = tab[good]
    df = pd.DataFrame(
        dict(
            m=c["Mag_Aper4"].astype(float),
            err=c["MagErr_Aper4"].astype(float),
            sn=(c["Flux_Aper4"] / c["FluxErr_Aper4"]).astype(float),
            ch=(c["X_Win"] // 1152 + 8 * (c["Y_Win"] > 4616)).astype(int) + 1,
        )
    )
    # Shift predictions east and west on the sky, not along the detection list.
    a = (
        root
        / "L4/known_asteroid_parts"
        / name.replace(".fits.gz", "_all_asteroids.fits")
    )
    ctl = {}
    if a.exists():
        p = fits.getdata(a)
        for shift in (0, -30, 30):
            dist = tree.query(
                xyz(p["ra"] + shift / 3600 / np.cos(np.deg2rad(p["dec"])), p["dec"])
            )[0]
            ctl["predictions"] = len(p)
            for radius in (1, 1.5, 3):
                ctl[f"n_{shift}_{radius}"] = sum(dist <= radius)
    return coords[good], df, len(tab), ctl


rows = []
depths = []
for seq, b in pd.read_csv("photo_fields.csv", dtype={"night": str}).groupby("series"):
    n = b.night.iloc[0]
    root = Path("/data/processed/2025") / n
    frames = []
    for r in b.itertuples():
        co, t, density, ctl = load(root, r.source_file)
        frames.append((co, t))
        s = t[t.sn.between(4.5, 5.5)]
        depths.append(
            dict(
                night=n,
                series=seq,
                file=r.source_file,
                N=len(s),
                m5=s.m.median(),
                q25=s.m.quantile(0.25),
                q75=s.m.quantile(0.75),
                model=r.limiting_mag,
                sky=r.sky_adu,
                seeing=r.seeing_arcsec,
                density=density,
                **ctl,
            )
        )
    co, t = frames[0]
    for i, (v, f) in enumerate(frames[1:], 1):
        dist, k = cKDTree(v).query(co)
        for key in ["m", "err"]:
            t[key + str(i)] = np.where(dist < 1, f[key].values[k], np.nan)
    t = t.dropna().copy()
    t["night"] = n
    t["series"] = seq
    t["seeing"] = b.seeing_arcsec.median()
    t["sky"] = b.sky_adu.median()
    t["density"] = density
    rows.append(t)
    if seq % 10 == 0:
        print(seq, n, len(t), flush=True)
pd.concat(rows).to_parquet("stars.parquet")
pd.DataFrame(depths).to_csv("depth_validation.csv", index=False)
