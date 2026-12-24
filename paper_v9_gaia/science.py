"""Rebuild orbital, geometric and precision layers from immutable row keys."""

import sys, json, os, shutil
from pathlib import Path
import numpy as np, pandas as pd
from parent import load, sha

sys.path.insert(0, "inputs/scripts")
import known_performance as kp, build_annual_statistics as ann
from build_annual_statistics import SkyCoord, u, Time, BarycentricMeanEcliptic, hp

style = Path("private/original/style_reference/pre_gaia")
data = Path("plot")
data.mkdir(exist_ok=True)
(data / "data").mkdir(exist_ok=True)


def evaluate(d, before):
    tag = "before" if before else "after"
    dest = Path("private") / tag
    dest.mkdir(exist_ok=True)
    kp.INPUT = Path("inputs")
    kp.TABLES = ann.TABLES = dest
    # objects() writes a compact copy, never let it write to frozen input
    shutil.copyfile(
        "inputs/annual_used_orbit_elements.csv.gz",
        dest / "annual_used_orbit_elements.csv.gz",
    )
    ann.INPUT = dest
    out = ann.DATA = kp.DATA = dest if before else data
    layer = out / "data"
    layer.mkdir(exist_ok=True)
    d = kp.with_residuals(d)
    d["object_key"] = ann.object_key(d)
    l = (
        pd.read_csv(
            "inputs/exposure_ledger.csv.gz",
            usecols=["exposure_key", "quality", "quality_exclusion", "raw_start_utc"],
        )
        .query("quality")
        .set_index("exposure_key")
    )
    for col in ["quality_exclusion", "raw_start_utc"]:
        d[col] = d.exposure_key.map(l[col])
    assert d.key.nunique() == d.object_key.nunique()
    obj = ann.objects(d)
    obj["multi"] = obj.nights > 1
    obj["multispan"] = obj.span_days.where(obj.multi)
    tab = obj.groupby("orbit_class").agg(
        N=("nights", "size"),
        Pos=("detections", "sum"),
        Multi=("multi", "sum"),
        Span=("multispan", "median"),
    )
    assert len(tab) == 7 and tab.Pos.sum() == len(d)
    tab.to_csv(f"tables/{tag}_regions.csv")
    fld = d.groupby(["key", "field_id"]).agg(
        nights=("night_id", "nunique"), rows=("utc", "size"), days=("utc", np.ptp)
    )
    fld.to_csv(dest / "fields.csv.gz")
    per = d.groupby("key").agg(
        nights=("night_id", "nunique"),
        positions=("utc", "size"),
        days=("utc", np.ptp),
        fields=("field_id", "nunique"),
    )
    per["repeat"] = fld.groupby(level=0).nights.max()
    per["singleDays"] = fld.groupby(level=0).days.max()
    per.to_csv(dest / "revisits.csv.gz")
    cross = per[(per.nights > 1) & (per["repeat"] == 1)]
    pairs, audit = kp.exposure_pairs(d)
    # Compare original prediction timestamps with physical midpoints
    z = d.set_index("exposure_key").utc.to_dict()
    dt = (pairs.exposure_key.map(z) - pairs.previous_exposure_key.map(z)) * 86400
    assert (dt > 0).all()
    rates = pairs.measured_rate_arcsec_h
    tail = pairs[(rates > 1000) | (dt < 30)]
    print(
        tag,
        "pairs",
        len(pairs),
        audit,
        "tail",
        len(tail),
        "fastest",
        rates.max(),
        "min seconds",
        dt.min(),
    )
    pairs.to_parquet(dest / "pairs.parquet")
    kp.histogram(
        rates, np.r_[0, np.geomspace(0.1, 10000, 76), np.inf], "figA1_measured_rate.csv"
    )
    # Preserve the original per-exposure ephemeris convention and record sensitivity to UTC.
    geom = kp.geometry(d)
    kp.histogram(geom.elongation_deg, np.linspace(0, 180, 61), "figA1_elongation.csv")
    sky = SkyCoord(
        d.obs_ra_win_deg.to_numpy() * u.deg, d.obs_dec_win_deg.to_numpy() * u.deg
    ).transform_to(BarycentricMeanEcliptic(equinox=Time("J2000")))
    pix = hp.ang2pix(128, sky.lon.deg, sky.lat.deg, lonlat=True)
    pixels = (
        pd.Series(pix)
        .value_counts()
        .sort_index()
        .rename_axis("ring_pixel")
        .reset_index(name="known_detections")
    )
    assert pixels.known_detections.sum() == len(d)
    pixels.to_csv(out / "fig03_known_ecliptic_nside128.csv", index=False)
    p = d[
        d.flag.eq(0) & d.magerr_aper4.gt(0) & d.flux_aper4.gt(0) & d.fluxerr_aper4.gt(0)
    ]
    ng = (
        d.groupby("night_id")
        .agg(
            n=("key", "size"),
            dra_median=("dra_arcsec", "median"),
            ddec_median=("ddec_arcsec", "median"),
        )
        .rename_axis("night")
    )
    ng.to_csv(layer / "fig05_d_nightly_offsets_and_counts.csv")
    g = np.load(style / "data/density_grids.npz")
    b = p[
        p.magerr_aper4.between(
            g["error_edges"][0], g["error_edges"][-1], inclusive="left"
        )
        & p.mag_aper4.between(9.5, 22, inclusive="left")
    ]
    for sub, col, file in [(b, "magerr_aper4", "b"), (d, "radial_arcsec", "c")]:
        rows = []
        for lo in np.arange(11, 22, 0.5):
            v = sub.loc[sub.mag_aper4.between(lo, lo + 0.5, inclusive="left"), col]
            rows.append(
                dict(g_aper_low=lo, g_aper_high=lo + 0.5, metric=col, **kp.describe(v))
            )
        df = pd.DataFrame(rows)
        if file == "c":
            df.insert(0, "radius_arcsec", 1.0)
        path = f"fig05_{file}_frozen_trends.csv"
        df.to_csv(layer / path, index=False)
        if before:
            old = pd.read_csv(style / "data" / path)
            assert np.array_equal(old.n, df.n)
            for c in ["median", "p16", "p84"]:
                np.testing.assert_allclose(old[c], df[c], atol=2e-7, equal_nan=True)
            print("trends", file, len(old), len(df), old.n.sum(), df.n.sum())
    g = np.load(style / "data/density_grids.npz")
    grids = {k: g[k] for k in ["mag_edges", "error_edges", "radial_edges"]}
    for sub, col, k, y in [
        (b, "magerr_aper4", "photo_n", "error_edges"),
        (d, "radial_arcsec", "astro_n", "radial_edges"),
    ]:
        grids[k] = np.histogram2d(sub.mag_aper4, sub[col], bins=[g["mag_edges"], g[y]])[
            0
        ].astype(int)
        print(k, len(sub), grids[k].sum(), "diff", np.abs(grids[k] - g[k]).sum())
    np.savez_compressed(layer / "density_grids.npz", **grids)
    (out / "summary.json").write_text(json.dumps({"fig05": {"night_n": len(ng)}}))
    for f in ["depth_sample.csv", "precision.csv"]:
        shutil.copyfile(style / "data" / f, layer / f)
    m = d.mag_aper4.between(14, 16, inclusive="left")
    vals = dict(
        positions=len(d),
        asteroids=len(obj),
        astNights=len(ng),
        radialOC=d.radial_arcsec.median(),
        speed=rates.median(),
        multi=obj.multi.sum(),
        multiSpan=obj.multispan.median(),
        goodPhot=len(p),
        ocMid=d.loc[m, "radial_arcsec"].median(),
        ocRA=ng.loc[20260103, "dra_median"],
        ocDec=ng.loc[20260103, "ddec_median"],
        typNights=per.nights.median(),
        mbFrac=100 * tab.at["Main belt", "N"] / len(per),
        step=rates.median() * 32 / 60,
        trail=rates.median() / 120,
        onlyCross=len(cross),
        object_nights=d.groupby(["key", "night_id"]).ngroups,
        pairs=len(pairs),
        utc_speed=(rates * pairs.separation_s / dt).median(),
        min_dt=dt.min(),
        max_speed=rates.max(),
        short=len(tail),
        below=(rates < 0.1).sum(),
        above=(rates >= 10000).sum(),
        elong=geom.elongation_deg.median(),
        janRA_rank=ng.dra_median.abs().rank(ascending=False).loc[20260103],
        janDec_rank=ng.ddec_median.abs().rank(ascending=False).loc[20260103],
    )
    print(vals)
    pd.Series(vals, name=tag).to_csv(f"tables/{tag}_science.csv")
    if before:
        for f in ["figA1_measured_rate.csv", "figA1_elongation.csv"]:
            print(
                "legacy diff",
                f,
                abs(
                    pd.read_csv(dest / f)["count"] - pd.read_csv(style / f)["count"]
                ).sum(),
            )


if __name__ == "__main__":
    for mode in sys.argv[1:]:
        evaluate(
            pd.read_parquet("private/before.parquet") if mode == "before" else load(),
            mode == "before",
        )
