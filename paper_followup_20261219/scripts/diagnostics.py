"""Trace epochs, reference site metadata, astrometric trends, SN coverage and photometry."""

import matplotlib.pyplot as plt
from annual import *
from shapely.geometry import Point, Polygon

l = ledger()
q = match(l, "known_matched").dropna(subset=["noon_night"])
assert (
    len(q) == 797887
    and q.object_key.nunique() == 80591
    and q.noon_night.nunique() == 167
)
headers = pd.read_csv(P / "headers.csv.gz", dtype={"night": str})
x = l.merge(
    headers,
    on=["night", "source_file"],
    how="left",
    suffixes=("", "_mask"),
    validate="1:1",
)
x["blank"] = x.observatory_header.isna()
x["header_recovered"] = x.site.notna()
x["blank_with_gmg"] = x.blank & x.site.eq("GMG")
x["start_delta"] = (
    (
        pd.to_datetime(x.start_utc, format="mixed", utc=True).astype("int64")
        / 1e9
        / 86400
        + 40587
    )
    - x.mjd_mask
).abs() * 86400
x["duration_error"] = abs(x.actual_exposure_s - x.exposure_mask)
trace = (
    x.groupby(["night", "noon_night"])
    .agg(
        n=("source_file", "size"),
        blank=("blank", "sum"),
        recovered=("header_recovered", "sum"),
        gmg_blank=("blank_with_gmg", "sum"),
        site=("site", "first"),
        longitude=("lon", "first"),
        latitude=("lat", "first"),
        height=("alt", "first"),
        max_clock_delta=("start_delta", "max"),
        max_duration_delta=("duration_error", "max"),
    )
    .reset_index()
)
print(
    trace[["n", "blank", "recovered", "gmg_blank"]].sum(),
    x.start_delta.max(),
    x.duration_error.max(),
    x.site.value_counts(),
)
trace.merge(
    pd.read_csv(P / "params.csv", dtype={"night": str}), on="night", validate="m:1"
).to_csv(T / "site_time_trace.csv", index=False)
q["timing_s"] = (
    q.epoch_mjd
    - (
        pd.to_datetime(q.mid_utc, format="mixed", utc=True).astype("int64")
        / 1e9
        / 86400
        + 40587
    )
) * 86400
q["channel"] = (q.x_win_px // 1152 + 8 * (q.y_win_px > 4616)).astype(int) + 1
q = q.sort_values("epoch_mjd")
g = q.groupby(K)
h = (g.epoch_mjd.transform("last") - g.epoch_mjd.transform("first")) * 24
east = (
    (
        (g.pred_ra_deg.transform("last") - g.pred_ra_deg.transform("first") + 180) % 360
        - 180
    )
    * 3600
    * np.cos(np.deg2rad(q.pred_dec_deg))
)
north = (g.pred_dec_deg.transform("last") - g.pred_dec_deg.transform("first")) * 3600
dist = np.hypot(east, north).replace(0, np.nan)
q["mu"] = dist / h
q["along"] = (east * q.dx + north * q.dy) / dist
q["across"] = (-north * q.dx + east * q.dy) / dist
night = q.groupby("noon_night").agg(
    n=("dx", "size"),
    n_vec=("along", "count"),
    objects=("object_key", "nunique"),
    dx=("dx", "median"),
    dy=("dy", "median"),
    oc=("rad", "median"),
    along=("along", "median"),
    across=("across", "median"),
    seeing=("seeing_arcsec", "median"),
    epoch_bias_s=("timing_s", "median"),
    epoch_min_s=("timing_s", "min"),
    epoch_max_s=("timing_s", "max"),
)
print(
    night.loc[["20260103", "20251214", "20251216"]].to_string(),
    q.timing_s.abs().quantile([0.5, 0.99, 1]),
)
night.to_csv(T / "night_oc.csv")
o = pd.read_csv(A / "figure_data/fig07_objects_orbits_revisits.csv.gz")
d = q[q.object_key.isin(o[o.a_au >= 5.4].object_key)]
d.groupby("object_key").agg(
    n=("rad", "size"),
    nights=("night", "nunique"),
    oc=("rad", "median"),
    outer=("rad", lambda v: sum(v > 0.8)),
    flags=("flag", lambda v: sum(v != 0)),
    first=("epoch_mjd", "min"),
    last=("epoch_mjd", "max"),
).to_csv(T / "distant28.csv")
nights = ["20251214", "20251216", "20260103"]
ctrl = night[(night.n > 500) & (night.dx.abs() < 0.1) & (night.dy.abs() < 0.1)]
ctrl = (ctrl.seeing - night.loc["20260103", "seeing"]).abs().nsmallest(3).index
selected = q[q.noon_night.isin(nights + list(ctrl))].copy()
selected["sequence"] = selected.groupby("noon_night").epoch_mjd.rank(method="dense")
selected.groupby(["noon_night", "channel"]).agg(
    n=("rad", "size"),
    dx=("dx", "median"),
    dy=("dy", "median"),
    mag=("mag_aper4", "median"),
    speed=("mu", "median"),
).to_csv(T / "channel_oc.csv")
fig, axes = plt.subplots(2, 3, figsize=(10, 5.4), layout="constrained")
for i, k in enumerate(
    ["sequence", "x_win_px", "y_win_px", "channel", "mag_aper4", "mu"]
):
    ax = axes.flat[i]
    for n, color in zip(
        [*nights, "Control"], ["#52806a", "#ad642f", "#155e87", "#8b8c93"]
    ):
        b = (
            selected[selected.noon_night.isin(ctrl)]
            if n == "Control"
            else selected[selected.noon_night == n]
        )
        a = b.groupby(pd.qcut(b[k], 10, duplicates="drop"), observed=True)[
            [k, "dx", "dy"]
        ].median()
        ax.plot(a[k], a.dx, ".-", label=n, color=color, ms=4)
        ax.plot(a[k], a.dy, "--", color=color, lw=1)
    ax.axhline(0, c=".7", lw=0.7)
    ax.set_xlabel(
        [
            "Exposure order",
            "X (pixel)",
            "Y (pixel)",
            "Channel",
            "W (mag)",
            "Motion (arcsec/h)",
        ][i]
    )
    if i % 3 == 0:
        ax.set_ylabel("Median O−C (arcsec)")
axes[0, 0].legend(frameon=False, fontsize=7, ncol=2)
fig.suptitle(
    "Astrometric offsets     •     East (solid) and north (dashed)", fontsize=12
)
fig.savefig("figures/astrometry.pdf")
sn = []
for r in l[
    (l.center_ra_deg - 66.1558857143).abs().lt(3)
    & (l.center_dec_deg - 33.8621121429).abs().lt(3)
].itertuples():
    poly = Polygon(
        [
            (getattr(r, f"l2_corner_{j}_ra"), getattr(r, f"l2_corner_{j}_dec"))
            for j in range(1, 5)
        ]
    )
    if poly.contains(Point(66.1558857143, 33.8621121429)):
        sn.append(
            [
                r.noon_night,
                r.file_name,
                r.start_utc,
                r.mid_utc,
                r.time_end_utc,
                (
                    pd.Timestamp("2026-01-08T19:09:14.112Z") - pd.Timestamp(r.mid_utc)
                ).total_seconds()
                / 3600,
            ]
        )
pd.DataFrame(sn, columns="night file start mid end hours_before_XOSS".split()).to_csv(
    T / "sn2026gm_coverage.csv", index=False
)
depth = pd.read_csv(P / "depth_validation.csv")
depth.to_csv(T / "depth_validation.csv", index=False)
t = pd.read_parquet(P / "stars.parquet")
t["delta"] = t.m1 - t.m2
t["z"] = t.delta / np.hypot(t.err1, t.err2)
t["similar"] = abs(np.log(t.err1 / t.err2)) <= np.log(1.25)
t["month"] = t.night.str[:6]
t["bin"] = np.floor(2 * t.m) / 2
t = t[t.bin.between(12, 20)].copy()


def iqr(v):
    return (v.quantile(0.75) - v.quantile(0.25)) / 1.349


res = []
t["sample"] = "all"
for col in ["sample", "month", "ch", "sky", "density", "seeing"]:
    key = pd.qcut(t[col], 3) if col in ["sky", "density", "seeing"] else t[col]
    for (grp, mag), b in t.groupby([key, "bin"], observed=True):
        if len(b) < 15:
            continue
        a = b[b.similar]
        res.append(
            [
                col,
                str(grp),
                mag,
                len(b),
                b.series.nunique() * 3,
                b.night.nunique(),
                len(a),
                b.err.median(),
                iqr(a.delta) / np.sqrt(2),
                b.delta.median(),
                b.z.median(),
                iqr(b.z),
            ]
        )
p = pd.DataFrame(
    res,
    columns="split level low_mag stars_per_triplet frames nights similar formal empirical median_delta z_med z_iqr_sigma".split(),
)
p.to_csv(T / "photometric_validation.csv", index=False)
print(p[p.split.eq("sample") & p.low_mag.isin([14, 16, 18, 19])].to_string(index=False))
print(
    "depth",
    depth.m5.count(),
    depth.m5.median(),
    depth.loc[depth.N.ge(10), "m5"].describe(),
)
t.groupby("night").agg(
    n=("m", "size"), median_delta=("delta", "median"), z_width=("z", iqr)
).to_csv(T / "night_repeat.csv")
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.4), layout="constrained")
a = p[(p.split == "sample") & (p.similar >= 30) & (p.low_mag >= 13)]
for key, color, label in [
    ("empirical", "#115f82", "Repeated stars"),
    ("formal", "#ae5320", "Catalog error"),
]:
    ax[0].semilogy(a.low_mag + 0.25, a[key], ".-", color=color, label=label)
ax[0].set(xlabel="First-visit W (mag)", ylabel="Per-visit scatter (mag)")
ax[0].legend(frameon=False)
b = depth[depth.N >= 10]
ax[1].scatter(b.model, b.m5, s=11, c="#115f82", alpha=0.6)
ax[1].plot([18, 21], [18, 21], ":", c=".45")
ax[1].set(xlabel="Background model (mag)", ylabel="Catalog S/N ≈ 5 (mag)")
fig.savefig("figures/photometric_validation.pdf")
