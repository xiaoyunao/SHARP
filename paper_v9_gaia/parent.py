from pathlib import Path
import os, sys, hashlib
import numpy as np, pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric


def sha(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def load():
    assert (
        sha("private/clean.parquet")
        == Path("tables/parent.sha256").read_text().split()[0]
    )
    d = pd.read_parquet("private/clean.parquet")
    assert d.input_row.is_unique and (d.sep > 1).all()
    return d


def initial():
    a = "annual/inputs/known_matched.parquet"
    b = "inputs/exposure_ledger.csv.gz"
    d = pd.read_parquet(a)
    d["input_row"] = np.arange(len(d))
    d["night"] = d.night.astype(str)
    d["objID"] = pd.to_numeric(d.obj_id)
    s = pd.read_parquet("private/flags.parquet")
    keys = ["night", "source_file", "objID"]
    assert len(s) == len(d) == 825431
    s["ambiguous"] = s.duplicated(keys, keep=False)
    d = d.merge(s.drop_duplicates(keys), on=keys, validate="m:1")
    assert (
        len(d) == 825431
        and np.allclose(d.mag_aper4, d.Mag_Aper4, equal_nan=True)
        and (d.Flag == d.flag).all()
    )
    l = pd.read_csv(
        b,
        usecols="night file_name exposure_key quality noon_night mid_utc ccd_zeropoint_rms field_id".split(),
        dtype={"night": str},
    )
    assert not l.duplicated(["night", "file_name"]).any()
    l = l[l.quality].copy().reset_index(drop=True)
    l["eid"] = l.index
    u = pd.to_datetime(l.mid_utc, format="ISO8601", utc=True)
    l["utc"] = Time(u.dt.tz_localize(None).to_numpy()).mjd
    l["night_id"] = (u - pd.Timedelta("4h")).dt.strftime("%Y%m%d").astype(int)
    assert (l.night_id == l.noon_night).all() and l.night_id.between(
        20251115, 20261114
    ).all()
    assert len(l) == l.exposure_key.nunique() == 53398 and l.night_id.nunique() == 168
    v = pd.read_csv(
        "base/ledger.csv.gz",
        dtype={"night": str},
        usecols=[
            "night",
            "file_name",
            "eid",
            "cycle_id",
            "start",
            "mjd",
            "pointing_group",
        ],
    )
    l = l.merge(v, on=["night", "file_name", "eid"], validate="1:1")
    assert len(l) == 53398 and (l.utc - l.mjd).abs().max() * 86400 < 0.01
    d["file_name"] = d.source_file.str.replace(
        r"_cat\.fits(?:\.gz)?$", ".fits", regex=True
    )
    d = d.merge(l, on=["night", "file_name"], validate="m:1")
    d["key"] = d.asteroid_number.fillna("S" + d.asteroid_name.str.strip())
    assert len(d) == 797887 and d.input_row.is_unique and d.key.nunique() == 80591
    d["dra_arcsec"] = (
        ((d.obs_ra_win_deg - d.pred_ra_deg + 180) % 360 - 180)
        * 3600
        * np.cos(np.deg2rad(d.pred_dec_deg))
    )
    d["ddec_arcsec"] = (d.obs_dec_win_deg - d.pred_dec_deg) * 3600
    d["radial_arcsec"] = np.hypot(d.dra_arcsec, d.ddec_arcsec)
    print(
        "parent",
        len(d),
        d.key.nunique(),
        u.min(),
        u.max(),
        l.file_name.duplicated().sum(),
        d.radial_arcsec.max(),
        (d.epoch_mjd - d.utc).abs().describe() * 86400,
    )
    Path("tables/inputs.sha256").write_text(
        "".join(
            sha(f) + "  " + f + "\n"
            for f in [
                a,
                b,
                "inputs/annual_used_orbit_elements.csv.gz",
                "private/flags.parquet",
            ]
        )
    )
    d.to_parquet("private/before.parquet", index=False)
    return d


def eligible(d, tag):
    cut = pd.DataFrame(
        dict(
            shared=d.ambiguous,
            repeat=d.duplicated(["key", "utc"], keep=False),
            flag=d.Flag != 0,
            noise=~(d.fluxerr_aper4 > 0),
            sn=~(d.flux_aper4 >= 10 * d.fluxerr_aper4),
            mag=~d.mag_aper4.between(9.5, 22),
            err=~d.magerr_aper4.between(0, 0.15, inclusive="right"),
            zp=~d.ccd_zeropoint_rms.between(0.001, 0.1),
            iso=(d.Flag_ISO != 0) | (d.Flag_ISO_Num != 0),
        )
    )
    a = d.loc[~cut.any(axis=1)]
    cut["short"] = False
    cut.loc[a.index, "short"] = a.groupby(["key", "night_id"]).utc.transform("size") < 3
    a = d.loc[~cut.any(axis=1)]
    cut["few"] = cut["nights"] = False
    cut.loc[a.index, "few"] = a.groupby("key").utc.transform("size") < 40
    cut.loc[a.index, "nights"] = a.groupby("key").night_id.transform("nunique") < 4
    cut.index = d.input_row
    cut.to_parquet(f"private/{tag}_cuts.parquet")
    pd.DataFrame(
        {"independent": cut.sum(), "remaining": (~cut.cummax(axis=1)).sum()}
    ).to_csv(f"tables/{tag}_cuts.csv")
    d = d.loc[~cut.any(axis=1).values].sort_values(["key", "utc"]).copy()
    d["number"] = d.key.astype(int)
    d["field_id"] = d.field_id.astype(int)
    print(tag, len(d), d.key.nunique())
    o = pd.read_csv(Path(".") / "inputs/annual_used_orbit_elements.csv.gz")
    o["key"] = (
        o.num.fillna(0)
        .astype(int)
        .astype(str)
        .where(o.num.gt(0), "S" + o.name.str.strip())
    )
    d = d.merge(
        o[["key", "a", "e", "incl", "M_epoch", "Arg_Peri", "Node", "n"]],
        on="key",
        how="left",
        validate="m:1",
    )
    assert d.a.notna().all()
    times, ix = np.unique(d.utc, return_inverse=True)
    t = Time(times, format="mjd", scale="utc")
    earth = (
        get_body_barycentric("earth", t) - get_body_barycentric("sun", t)
    ).xyz.value[:, ix]
    days = t.tdb.mjd[ix] - Time("2026-03-01", scale="tdb").mjd
    a, e, i, M, w, node, n = d[
        ["a", "e", "incl", "M_epoch", "Arg_Peri", "Node", "n"]
    ].values.T
    i, w, node = np.deg2rad([i, w, node])
    c, s = np.cos, np.sin
    eps = np.deg2rad(23.4392911)
    lt = 0
    for _ in range(3):
        m = np.deg2rad(M + n * (days - lt))
        E = m.copy()
        for j in range(10):
            E -= (E - e * s(E) - m) / (1 - e * c(E))
        x, y = a * (c(E) - e), a * np.sqrt(1 - e**2) * s(E)
        u, v = x * c(w) - y * s(w), x * s(w) + y * c(w)
        X, Y, Z = (
            u * c(node) - v * c(i) * s(node),
            u * s(node) + v * c(i) * c(node),
            v * s(i),
        )
        vec = np.array([X, Y * c(eps) - Z * s(eps), Y * s(eps) + Z * c(eps)]) - earth
        dist = np.linalg.norm(vec, axis=0)
        lt = dist * 499.004784 / 86400
    d["emit"] = t.tdb.mjd[ix] - lt
    d["light_seconds"] = lt * 86400
    d["err"] = np.hypot(d.magerr_aper4, 0.03)
    if tag == "before":
        q = pd.read_parquet("annual/period_analysis/annual_20261218/points.parquet")
        assert (
            len(d) == len(q) == 52271
            and np.array_equal(q.input_row, d.input_row)
            and np.allclose(d.emit, q.emit, atol=1.0e-9, rtol=0)
        )
    d.to_parquet(f"private/{tag}_points.parquet", index=False)


if __name__ == "__main__":
    if sys.argv[1] == "before":
        eligible(initial(), "before")
    else:
        eligible(load(), "after")
