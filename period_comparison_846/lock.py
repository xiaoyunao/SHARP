from pathlib import Path
import hashlib, sys
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy.utils import iers
from astropy.utils.data import conf

conf.allow_internet = False
iers.conf.auto_download = False


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def lock():
    path = Path("inputs")
    hashes = {
        p.name: sha(p)
        for p in sorted(path.iterdir())
        if p.is_file() and not p.name.startswith(".")
    }
    assert (
        hashes["after_points.parquet"]
        == "f077c9d2cec5596f3ec137e9ac880b9d7fd999c65a9461e96e3afd0db065f0c1"
    )
    d = pd.read_parquet(path / "after_points.parquet")
    ids = (
        pd.read_csv(
            path / "after_references.csv", usecols=["number", "points", "nights"]
        )
        .set_index("number")
        .sort_index()
    )
    assert ids.index.is_unique and len(ids) == 846 and len(d) == 51753
    pd.testing.assert_frame_equal(
        ids,
        d.groupby("number").agg(points=("eid", "size"), nights=("night_id", "nunique")),
    )
    assert (
        d.input_row.is_unique
        and not d.duplicated(["number", "eid"]).any()
        and not d.duplicated(["eid", "objID"]).any()
    )
    assert (d.noon_night == d.night_id).all() and (
        d.number == d.asteroid_number.astype(int)
    ).all()
    assert (
        np.isfinite(
            d[
                [
                    "mag_aper4",
                    "magerr_aper4",
                    "err",
                    "emit",
                    "utc",
                    "Mag_Aper3",
                    "Mag_Aper5",
                ]
            ]
        )
        .all()
        .all()
    )
    assert (d.magerr_aper4 > 0).all() and (d.magerr_aper4 < 1).all()
    np.testing.assert_array_equal(d.err, np.hypot(d.magerr_aper4, 0.03))
    keys = ["number", "eid", "input_row"]
    hashes["sorted_keys.csv"] = hashlib.sha256(
        d[keys].sort_values(keys).to_csv(index=False).encode()
    ).hexdigest()
    Path("input_hashes.sha256").write_text(
        "".join(f"{v}  {k}\n" for k, v in hashes.items())
    )
    times, ix = np.unique(d.utc, return_inverse=True)
    t = Time(times, format="mjd", scale="utc")
    np.testing.assert_allclose(
        (t.tdb.mjd[ix] - d.emit) * 86400, d.light_seconds, atol=1e-6, rtol=0
    )
    earth = (
        get_body_barycentric("earth", t, ephemeris="builtin")
        - get_body_barycentric("sun", t, ephemeris="builtin")
    ).xyz.to_value("au")[:, ix]
    a, e, i, M, w, node, n = d[
        ["a", "e", "incl", "M_epoch", "Arg_Peri", "Node", "n"]
    ].values.T
    i, w, node = np.deg2rad([i, w, node])
    c, s = np.cos, np.sin
    eps = np.deg2rad(23.4392911)
    m = np.deg2rad(M + n * (d.emit.to_numpy() - Time("2026-03-01", scale="tdb").mjd))
    E = m.copy()
    for _ in range(10):
        E -= (E - e * s(E) - m) / (1 - e * c(E))
    x, y = a * (c(E) - e), a * np.sqrt(1 - e**2) * s(E)
    u, v = x * c(w) - y * s(w), x * s(w) + y * c(w)
    X, Y, Z = (
        u * c(node) - v * c(i) * s(node),
        u * s(node) + v * c(i) * c(node),
        v * s(i),
    )
    pos = np.array([X, Y * c(eps) - Z * s(eps), Y * s(eps) + Z * c(eps)])
    r = np.linalg.norm(pos, axis=0)
    delta = np.linalg.norm(pos - earth, axis=0)
    np.testing.assert_allclose(delta * 499.004784, d.light_seconds, rtol=0, atol=1e-5)
    ca = (pos * (pos - earth)).sum(axis=0) / (r * delta)
    np.testing.assert_allclose(
        ca,
        (r * r + delta * delta - (earth * earth).sum(axis=0)) / (2 * r * delta),
        atol=1e-12,
        rtol=0,
    )
    d["r"], d["delta"], d["alpha"], d["D"] = (
        r,
        delta,
        np.arccos(ca),
        5 * np.log10(r * delta),
    )
    assert (d.alpha > 0).all() and (d.alpha < np.pi / 2).all()
    ill = pd.read_csv(path / "illustrated_epochs.csv", float_precision="round_trip")
    assert len(ill) == 335 and ill.number.nunique() == 5
    q = d[d.number.isin(ill.number)].merge(
        ill[keys + ["night_id", "W", "emit", "err", "correction", "mag_aper4"]],
        on=keys + ["night_id"],
        validate="1:1",
        suffixes=("", "_ill"),
    )
    assert len(q) == len(ill) == d.number.isin(ill.number).sum()
    for col in ("emit", "err"):
        np.testing.assert_allclose(q[col], q[col + "_ill"], rtol=0, atol=1e-10)
    np.testing.assert_allclose(q.W, q.mag_aper4, atol=1e-6, rtol=0)
    np.testing.assert_allclose(
        q.mag_aper4 + q.correction, q.mag_aper4_ill, atol=1e-10, rtol=0
    )
    q["mag_aper4"] = q.mag_aper4_ill
    for col in ["Mag_Aper3", "Mag_Aper5"]:
        q[col] += q.correction
    d.to_parquet("native.parquet")
    q.to_parquet("illustrated.parquet")
    print(
        "locked",
        hashes["sorted_keys.csv"],
        np.rad2deg(d.alpha).agg(["min", "max"]).to_dict(),
    )
