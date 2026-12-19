"""Station. Compare pinned and later Lowell catalogs, including unnumbered bodies.
Only local propagation. Coarse two-body cone followed by ALEPH n-body propagation.
"""

import numpy as np
import pandas as pd
from pathlib import Path
from astropy.coordinates import EarthLocation, SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers
import astropy.units as u
import hashlib
from aleph.Query import Query

iers.conf.auto_download = False
iers.earth_orientation_table.set(iers.IERS_A.open("paper_iers.all"))
loc = EarthLocation.from_geodetic(117.575, 40.393, 960)


def events():
    m = pd.read_csv("morph.csv")
    m["mid"] = m.header_mjd + m.exp / 172800
    return m.merge(
        pd.read_csv("cross.csv")[
            ["night", "trk_sub", "linkage_id", "identity_status", "iau_designation"]
        ],
        on=["night", "trk_sub"],
        validate="m:1",
    ).query(
        "identity_status not in ['identified_natural_satellite','identified_comet']"
    )


def catalog(path, tag):
    raw = np.fromfile(path, dtype="S268")
    assert path.stat().st_size == len(raw) * 268
    sha = hashlib.file_digest(path.open("rb"), "sha256").hexdigest()
    if tag == "pinned":
        assert sha == "ea22c7062e7349d9add34fb64835916d66705ad60a717cc7c86a0c47f5aa3040"
    x = raw.view("S1").reshape(-1, 268)

    def col(i, j):
        return x[:, i:j].copy().view("S" + str(j - i)).ravel()

    def ang(i, j):
        return np.deg2rad(col(i, j).astype(float))

    a = col(168, 181).astype(float)
    e = col(158, 168).astype(float)
    mean = ang(115, 125)
    peri = ang(126, 136)
    node = ang(137, 147)
    inc = ang(147, 157)
    dates, idx = np.unique(col(106, 114), return_inverse=True)
    epoch = Time(
        [f"{s[:4]}-{s[4:6]}-{s[6:]}" for s in dates.astype(str)], scale="tdb"
    ).jd[idx]
    omega = 0.01720209895 / a**1.5
    co, so, ci, si, cw, sw = (
        np.cos(node),
        np.sin(node),
        np.cos(inc),
        np.sin(inc),
        np.cos(peri),
        np.sin(peri),
    )
    ep = np.deg2rad(23.4392911)

    def rotate(X, Y, Z):
        return X, Y * np.cos(ep) - Z * np.sin(ep), Y * np.sin(ep) + Z * np.cos(ep)

    A = rotate(co * cw - so * sw * ci, so * cw + co * sw * ci, sw * si)
    B = rotate(-co * sw - so * cw * ci, -so * sw + co * cw * ci, cw * si)

    def select(r):
        t = Time(r.mid, format="mjd", scale="utc")
        pos = (
            get_body_barycentric("earth", t) - get_body_barycentric("sun", t)
        ).xyz.to_value(u.au)
        M = mean + omega * (t.tdb.jd - epoch)
        E = M + e * np.sin(M)
        for _ in range(6):
            E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        xx = a * (np.cos(E) - e)
        yy = a * np.sqrt(1 - e * e) * np.sin(E)
        xyz = [i * xx + j * yy - k for i, j, k in zip(A, B, pos)]
        q = SkyCoord(r.ra, r.dec, unit="deg").cartesian.xyz.value
        along = sum(c * k for c, k in zip(xyz, q))
        return np.flatnonzero(
            along > np.cos(np.deg2rad(0.75)) * np.sqrt(sum(c * c for c in xyz))
        )

    def run():
        v = events()
        result = []
        for i, (tid, b) in enumerate(
            v.sort_values("iau_designation").groupby("trk_sub", sort=False)
        ):
            sub = select(b.iloc[0])
            dest = Path("cone.dat")
            raw[sub].tofile(dest)
            q = Query(service="Lowell", filename=str(dest.resolve()), open_db=False)
            for j, r in enumerate(b.itertuples()):
                xy = SkyCoord(r.ra, r.dec, unit="deg")
                eph = q.query_mixed_cat(
                    field_center=xy,
                    radius=180 * u.arcsec,
                    epoch=Time(r.mid, format="mjd", scale="utc"),
                    observer=loc,
                    confidence_radius=0.82 * u.deg,
                    njobs=1,
                )
                rec = dict(
                    snapshot=tag,
                    sha256=sha,
                    n_orbits=len(raw),
                    trk_sub=tid,
                    seq=r.seq,
                    n_pre=len(sub),
                    n_cone=0,
                )
                if eph is not None and len(eph):
                    ra = np.asarray(eph["ra"])
                    dec = np.asarray(eph["dec"])
                    sep = xy.separation(SkyCoord(ra, dec, unit="deg")).arcsec
                    rec["n_cone"] = len(sep)
                    for rank, k in enumerate(np.argsort(sep)[:2], 1):
                        obj = str(eph["name"][k]).strip()
                        num = str(eph["number"][k]).strip()
                        key = num if num not in ("", "nan", "None", "--") else obj
                        rec.update(
                            {
                                f"id{rank}": key,
                                f"v{rank}": float(np.asarray(eph["V"])[k]),
                                f"dist{rank}": sep[k],
                            }
                        )
                        if rank == 1:
                            rec.update(
                                dx=((r.ra - ra[k] + 180) % 360 - 180)
                                * np.cos(np.deg2rad(dec[k]))
                                * 3600,
                                dy=(r.dec - dec[k]) * 3600,
                            )
                            rr = [
                                s for s in raw[sub] if s[7:25].decode().strip() == obj
                            ]
                            if rr:
                                rec.update(
                                    arc=rr[0][95:100].decode().strip(),
                                    computed=rr[0][182:190].decode().strip(),
                                    orbit_epoch=rr[0][106:114].decode().strip(),
                                )
                result.append(rec)
            if i % 5 == 0:
                print(tag, i, tid, rec.get("id1"), rec.get("dist1"), flush=True)
            pd.DataFrame(result).to_csv(tag + ".csv", index=False)

    run()


if __name__ == "__main__":
    for tag, path in [
        ("pinned", Path("astorb.dat")),
        ("current", Path("/pipeline/xiaoyunao/known_asteroid/astorb.dat")),
    ]:
        catalog(path, tag)
