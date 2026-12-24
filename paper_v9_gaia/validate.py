"""Independent release checks. Original stellar cohorts are intentionally frozen."""

from pathlib import Path
import os, sys, json, pandas as pd, numpy as np
from parent import load, sha
from astropy.io import fits

sys.path.insert(0, os.environ["SEVEN"])
from response_map import predict

t = Path("tables")


def csv(f, **kw):
    return pd.read_csv(f, **kw)


c = load()
d = pd.read_parquet("private/audit.parquet")
assert d.input_row.is_unique and len(d) == len(c) + sum(~d.keep)
assert np.array_equal(c.input_row, d.input_row[d.keep])
b = csv(t / "before_comparisons.csv")
a = csv(t / "after_comparisons.csv")
tot = b.merge(a, on="number", how="outer", suffixes=("_pre", "_post"), indicator=True)
tot.to_csv(t / "membership.csv", index=False)
z = csv("seven/quality.csv")
cor = -predict(z.x, z.y, json.load(open("seven/model.json")), "smoothnative")
np.testing.assert_allclose(cor, z.correction, atol=1e-12)
p = csv("plot/data/illustrated_epochs.csv")
r = csv("plot/data/illustrated_fits.csv")
assert p.input_row.is_unique and p.input_row.isin(c.input_row).all()
np.testing.assert_allclose(p.mag_aper4, p.W + p.correction, atol=2e-6)
q = pd.read_parquet("private/after_points.parquet")
for k, g in p.groupby("number"):
    row = r[r.number == k].iloc[0]
    assert (
        set(g.input_row) == set(q.input_row[q.number == k])
        and len(g) == row.points
        and g.night_id.nunique() == row.nights
    )
    assert abs(np.ptp(g.emit) - row.span_d) < 1.0e-8
    assert np.isclose(np.mean((g.mag_aper4 - g.order2) ** 2) ** 0.5, row.rms_mag)
s = csv(t / "after_selected.csv")
assert len(s) == 85 and s.recovered.sum() == 80 and s.ref_h.count() == 81
assert s.loc[s.ref_h.notna() & ~s.recovered, "number"].tolist() == [1557]
assert set(s.number[s.ref_h.isna()]) == set(r.number) - {104179}
assert (
    csv(t / "after_references.csv")
    .query("number in @r.number")
    .mp3c.eq("unlisted")
    .all()
)
old = pd.read_parquet("private/before_points.parquet")
removed = old[~old.input_row.isin(q.input_row)].copy()
removed["gaia"] = ~removed.input_row.isin(c.input_row)
removed[["input_row", "number", "night_id", "gaia"]].to_csv(
    t / "period_attrition.csv", index=False
)
print(
    removed.query("number in [1514,104179,190434]")
    .groupby(["number", "night_id"])
    .gaia.agg(["size", "sum"])
)
assert q.input_row.isin(old.input_row).all()
q[
    [
        "input_row",
        "number",
        "night_id",
        "field_id",
        "eid",
        "utc",
        "emit",
        "light_seconds",
        "mag_aper4",
        "magerr_aper4",
        "err",
        "Mag_Aper3",
        "Mag_Aper5",
    ]
].to_csv(t / "period_epochs.csv.gz", index=False)
x = csv("plot/data/depth_sample.csv")
y = csv("seven/depth_frames.csv")
assert len(x) == len(y) == 670
z = x.merge(y, on="eid", validate="1:1")
np.testing.assert_allclose(z.native_x, z.native_y, equal_nan=True)
assert np.array_equal(z.weight_x, z.weight_y)
x = x[x.channels >= 12].sort_values("native")
near = x[x.near_new]
assert np.array_equal(x.near_new, x.delta_new_days.abs() <= 3)


def quant(g):
    return g.native.iloc[
        np.searchsorted(g.weight.cumsum(), np.array([0.25, 0.5, 0.75]) * g.weight.sum())
    ].to_list()


print(
    "depth",
    len(x),
    x.weight.sum(),
    x.night.nunique(),
    quant(x),
    len(near),
    near.night.nunique(),
    quant(near),
)
assert (len(x), x.weight.sum(), x.night.nunique(), len(near), near.night.nunique()) == (
    620,
    49666,
    167,
    121,
    35,
)
np.testing.assert_allclose(quant(x), [18.4384, 18.9359, 19.1801], atol=1e-4)
assert abs(quant(near)[1] - 19.1278) < 1.0e-4
v = csv("seven/repeat.csv").query(
    "support==8 and split in ['all','new_stars'] and model in ['delta','after']"
)
h = v.query("cls=='field' and split=='new_stars'").set_index("model")
assert (h.edges == 474).all() and np.allclose(
    h.loc[["delta", "after"], "common"], [0.04624, 0.02216], atol=0.00001
)
v.to_csv(t / "stellar_pairs.csv", index=False)
w = csv("base/holdout.csv").query("W_low==16").set_index("cls")
assert np.isclose(w.at["field", "predicted"], 1.0221, atol=0.0001)
m = csv("base/precision.csv").query("cls=='same'").set_index("W")
np.testing.assert_allclose(m.loc[[14.25, 18.25], "z_half68"], [2.57, 0.98], atol=0.001)
assert abs(m.at[16.25, "single"] - 0.025) < 0.0001
m0 = csv("plot/data/precision.csv").query("cls=='same'").set_index("W")
np.testing.assert_allclose(m0.single, m.loc[m0.index, "single"], equal_nan=True)
stats = {
    "depth": quant(x),
    "new_moon": quant(near),
    "usable": len(x),
    "weighted": int(x.weight.sum()),
    "near": len(near),
    "near_nights": near.night.nunique(),
    "single": m.at[16.25, "single"],
    "normalized": m.loc[[14.25, 18.25], "z_half68"].to_list(),
    "holdout": w.loc[["same", "field"], ["native", "predicted"]].to_dict(),
    "v6_noise": json.load(open(Path(os.environ["OLD"]) / "private/model.json")),
}
(t / "stars.json").write_text(json.dumps(stats, indent=2))
# Exact matched parent on the unshifted diagnostic frames.
z = pd.read_parquet("private/shift_match.parquet")
m = csv(t / "shift_trials.csv")
a = d[d.eid.isin(m.eid)]
cols = ["eid", "obs_ra_win_deg", "obs_dec_win_deg", "keep"]
pd.testing.assert_frame_equal(
    a[cols].sort_values(cols).reset_index(drop=True),
    z[z.offset == 0][cols].sort_values(cols).reset_index(drop=True),
    rtol=0,
    atol=2e-14,
)
print("control frames", m.eid.nunique(), m.night.nunique())
tail = csv("private/after/motion_tail_audit.csv")
tail[
    [
        "object_key",
        "noon_night",
        "separation_s",
        "predicted_rate_arcsec_h",
        "measured_rate_arcsec_h",
        "audit_flag",
    ]
].to_csv(t / "fast.csv", index=False)
print(tail[["object_key", "measured_rate_arcsec_h", "predicted_rate_arcsec_h"]])
g = csv("plot/data/fig05_d_nightly_offsets_and_counts.csv")
assert (
    g.n.sum() == len(c)
    and g[["dra_median", "ddec_median"]].min().min() >= -0.15
    and g[["dra_median", "ddec_median"]].max().max() <= 0.49
)
assert (
    len(c)
    == csv("plot/fig03_known_ecliptic_nside128.csv").known_detections.sum()
    == csv("plot/figA1_elongation.csv")["count"].sum()
)
assert csv("plot/figA1_measured_rate.csv")["count"].sum() == 477138
print("OK")
archive = Path(os.environ["P"]) / "data/heliolincrr"
rows = []
for n in sorted(d.night.unique()):
    x = archive / n
    log = x / "tracklets_linreproj/make_tracklet.log"
    link = x / "rr_links/rr_summary.json"
    orbit = x / "rr_links/orbit_confirm/orbit_links.fits"
    base = dict(night=n, log=log.exists(), link=link.exists(), orbit=orbit.exists())
    if log.exists():
        with open(log) as f:
            base["range3_63"] = "vmin=3.0 vmax=63.0" in f.read(1500)
    if link.exists():
        a = json.loads(link.read_text())["params"]
        base.update(
            direction=a.get("direction_thresh_deg"),
            speed=a.get("speed_thresh_arcsec_per_hour"),
        )
    if orbit.exists():
        h = fits.getheader(orbit, 1)
        for k in [
            "PROFILE",
            "N_HYPOS",
            "min_init_earth_au",
            "max_v_kms",
            "seed_max_v_kms",
            "single_rms_arcsec",
        ]:
            base[k] = h.get(k)
    rows.append(base)
a = pd.DataFrame(rows)
a.to_csv(t / "archived_runs.csv", index=False)
print("archived", a.drop(columns="night").value_counts(dropna=False).head(10))
