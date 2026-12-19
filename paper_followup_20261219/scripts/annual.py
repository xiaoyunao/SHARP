"""Independent joins for annual recovery, triplets and replay sampling. Run from followup/."""

from pathlib import Path
import sys
import json
import pandas as pd
import numpy as np
from astropy.coordinates import angular_separation

A = Path("../paper_revision_20261115")
I = A / "inputs"
T = Path("tables")
P = Path("private")
P.mkdir(exist_ok=True)
sys.path.insert(0, str(A / "scripts"))
from replay_frozen_recovery import object_key, normalize_obj_id

K = ["noon_night", "object_key"]
D = ["night", "obs_key"]
J = ["night", "linkage_id"]


def ledger():
    l = pd.read_csv(
        A / "tables/exposure_ledger.csv.gz",
        dtype={"night": str, "noon_night": str},
        low_memory=False,
    )
    l = l.loc[l.quality].copy()
    l["source_file"] = l.file_name.str.replace(".fits", "_cat.fits.gz", regex=False)
    return l.sort_values("mid_utc")


def match(l, name):
    d = pd.read_parquet(I / (name + ".parquet"))
    d["night"] = d.night.astype(str)
    d["object_key"] = object_key(d).astype(str)
    d["oid"] = d.obj_id.map(normalize_obj_id)
    d["obs_key"] = d.source_file + ":" + d.oid
    d["dx"] = (
        ((d.obs_ra_win_deg - d.pred_ra_deg + 180) % 360 - 180)
        * np.cos(np.deg2rad(d.pred_dec_deg))
        * 3600
    )
    d["dy"] = (d.obs_dec_win_deg - d.pred_dec_deg) * 3600
    d["rad"] = np.hypot(d.dx, d.dy)
    return d.merge(
        l[
            [
                "night",
                "source_file",
                "field_id",
                "mid_utc",
                "noon_night",
                "exposure_key",
                "seeing_arcsec",
                "sky_adu",
            ]
        ],
        on=["night", "source_file"],
        how="left",
        validate="m:1",
    )


def stages(name):
    base = pd.read_parquet("../paper_revision_20261015/inputs/" + name + ".parquet")
    extra = pd.read_parquet(I / (name + "_incremental.parquet"))
    rec = pd.read_parquet(I / (name + "_reconstructed.parquet"))
    for v in (base, extra, rec):
        v["night"] = v.night.astype(str)
    return pd.concat(
        [base, extra[~extra.night.isin(base.night)], rec], ignore_index=True
    )


def sep(a, b, c, d):
    return np.rad2deg(angular_separation(*map(np.deg2rad, (a, b, c, d)))) * 3600


def main():
    l = ledger()
    d = match(l, "known_mask15")
    ids = d[D + ["object_key"]].drop_duplicates()
    amb = ids.duplicated(D, keep=False)
    o = stages("orbit_obs_residuals").drop_duplicates(J + ["obs_key"])
    links = stages("orbit_links").drop_duplicates(J)
    o = o.merge(ids[~amb], on=D, how="left", validate="m:1")
    g = o.groupby(J).object_key
    good = (g.transform("size") == g.transform("count")) & (g.transform("nunique") == 1)
    q = d[d.noon_night.notna()].sort_values(["epoch_mjd", "rad"])
    support = q[D + K + ["source_file"]].drop_duplicates()
    ok = o[good].merge(support, on=D + ["object_key"], validate="m:1")
    n = ok.groupby(J + K).source_file.nunique().reset_index(name="n")
    success = (
        n[n.n >= 3]
        .merge(links, on=J, validate="m:1")
        .groupby(K)
        .agg(link=("n", "size"), fit=("fit_ok", "any"), good=("is_good", "any"))
    )
    q = q.drop_duplicates(K + ["exposure_key"]).copy()
    x = (
        q.groupby(K)
        .agg(
            n=("source_file", "size"),
            mag=("mag_aper4", "median"),
            t0=("epoch_mjd", "first"),
            t2=("epoch_mjd", "last"),
            a=("pred_ra_deg", "first"),
            b=("pred_dec_deg", "first"),
            c=("pred_ra_deg", "last"),
            d=("pred_dec_deg", "last"),
        )
        .join(success)
    )
    x["span"] = (x.t2 - x.t0) * 1440
    x["mu"] = (
        np.hypot(
            ((x.c - x.a + 180) % 360 - 180) * np.cos(np.deg2rad((x.b + x.d) / 2)),
            x.d - x.b,
        )
        * 216000
        / x.span
    )
    x["step"] = x.mu * x.span / 120
    x["gc_mu"] = sep(x.a, x.b, x.c, x.d) * 60 / x.span
    x["hit"] = x.link.notna()
    z = x[x.n.ge(3) & x.mu.between(3, 63)].copy()
    frozen = pd.read_parquet(I / "blinded_known_recovery_by_object.parquet")
    f = frozen[frozen.eligible_ge3_and_rate & frozen.evaluated].set_index(K)
    assert len(z) == len(f) and z.index.isin(f.index).all()
    assert np.array_equal(z.hit, f.loc[z.index].strict_linked)
    assert np.allclose(z.mu, f.loc[z.index].first_last_rate_arcsec_per_hour)
    assert np.allclose(z.mag, f.loc[z.index].median_measured_mag, equal_nan=True)
    audit = dict(
        frames=len(l),
        physical_nights=l.noon_night.nunique(),
        misfiled=len(l[(l.night == "20260414") & (l.noon_night == "20260413")]),
        june5=len(l[l.noon_night == "20260605"]),
        directories_without_link_rows=sorted(set(l.night) - set(links.night)),
        ambiguous_keys=len(ids[amb].drop_duplicates(D)),
        eligible=len(z),
        objects=z.index.get_level_values(1).nunique(),
        nights=z.index.get_level_values(0).nunique(),
        strict=z.hit.sum(),
        fit=z.fit.sum(),
        good=z.good.sum(),
        multi_pure_links=(z.link > 1).sum(),
        delta_gc_max=(z.mu - z.gc_mu).abs().max(),
        gc_membership_changes=(
            (x.n >= 3) & (x.mu.between(3, 63) != x.gc_mu.between(3, 63))
        ).sum(),
        duplicate_object_frames=len(d[d.noon_night.notna()]) - len(q),
    )
    print(audit, flush=True)
    (T / "annual_audit.json").write_text(json.dumps(audit, indent=2, default=int))
    z = z.reset_index()
    z["fit"] = z.fit.eq(True)
    z["good"] = z.good.eq(True)
    z["rate"] = pd.cut(z.mu, [3, 5, 10, 40, 63.001], right=False)
    z["brightness"] = pd.cut(z.mag, [-np.inf, 18, 19, 20, np.inf], right=False)
    z["lost"] = ~z.hit
    z.groupby(["rate", "brightness"], observed=True, dropna=False).agg(
        eligible=("n", "size"),
        identities=("object_key", "nunique"),
        nights=("noon_night", "nunique"),
        strict=("hit", "sum"),
        failed=("lost", "sum"),
        fit=("fit", "sum"),
        good=("good", "sum"),
    ).to_csv(T / "loss_budget.csv")
    z = z.drop(columns=["rate", "brightness"])
    z.to_parquet(P / "objects.parquet")
    q[
        [
            "night",
            "source_file",
            "oid",
            "object_key",
            "epoch_mjd",
            "pred_ra_deg",
            "pred_dec_deg",
            "mag_aper4",
            "rad",
            "x_win_px",
            "y_win_px",
        ]
    ].to_parquet(P / "labels.parquet")
    v = q.merge(z[z.n == 3][K], on=K).sort_values(K + ["epoch_mjd"])
    assert v.groupby(K).source_file.nunique().eq(3).all()
    u = z[z.n == 3].set_index(K).sort_index().copy()
    for i in range(3):
        w = v.iloc[i::3].set_index(K)
        for key, src in zip(
            "ftxyABosrF",
            [
                "source_file",
                "epoch_mjd",
                "obs_ra_win_deg",
                "obs_dec_win_deg",
                "pred_ra_deg",
                "pred_dec_deg",
                "oid",
                "seeing_arcsec",
                "rad",
                "field_id",
            ],
        ):
            u[key + str(i)] = w[src]
    for i in [0, 1]:
        j = str(i + 1)
        h = str(i)
        u["gap" + h] = (u["t" + j] - u["t" + h]) * 1440
        for name, a, b in [("pred", "A", "B"), ("obs", "x", "y")]:
            u[name + h] = sep(u[a + h], u[b + h], u[a + j], u[b + j])
        u["rate" + h] = u["obs" + h] * 60 / u["gap" + h]
        u["norm" + h] = u["obs" + h] * 2 / (u["s" + h] + u["s" + j])
    u["min_rate"] = u[["rate0", "rate1"]].min(axis=1)
    u["min_obs"] = u[["obs0", "obs1"]].min(axis=1)
    u["min_pred"] = u[["pred0", "pred1"]].min(axis=1)
    u["min_seeing_units"] = u[["norm0", "norm1"]].min(axis=1)
    u["same_label"] = (u.F0 == u.F1) & (u.F1 == u.F2)
    u = u.reset_index()
    u["sid"] = np.arange(len(u))
    l["visits"] = l.groupby(["noon_night", "field_id"]).source_file.transform("size")
    u = u.merge(
        l[["source_file", "noon_night", "visits", "night"]].rename(
            columns={"source_file": "f0"}
        ),
        on=["noon_night", "f0"],
        validate="m:1",
    )
    u.to_parquet(P / "triples.parquet")
    print("triples", len(u))


if __name__ == "__main__":
    main()
