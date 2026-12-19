"""Measure overlaps in a local equal-area projection and compare plans on common nights."""

from annual import *
from astropy.coordinates import SkyCoord, GeocentricTrueEcliptic
from astropy.io import fits
from shapely.geometry import Polygon
from scipy.spatial import cKDTree

f = fits.getdata(I / "survey_fov_footprints_with_visibility.fits")
ra, dec = f["center_ra"], f["center_dec"]
v = SkyCoord(ra, dec, unit="deg")
c = v.transform_to(GeocentricTrueEcliptic(equinox="J2000"))
lat = c.lat.deg.round(5)
lon = c.lon.deg % 360
lon[np.isclose(lon, 360, rtol=0, atol=1e-8)] = 0
data = []
for k, level in enumerate(sorted(set(lat))):
    ids = np.where(lat == level)[0]
    xx = np.sort(lon[ids])
    delta = np.diff(np.r_[xx, xx[0] + 360]) * np.cos(np.deg2rad(level))
    data.append([k, level, len(xx), xx[0], np.median(delta), delta.min(), delta.max()])
pd.DataFrame(
    data,
    columns="row beta n minimum_longitude median_step_cosbeta shortest longest".split(),
).to_csv(T / "grid.csv", index=False)


def polygon(i, j):
    a = np.deg2rad([f[f"corner_ra_{k}"][i] - ra[j] for k in range(1, 5)])
    d = np.deg2rad([f[f"corner_dec_{k}"][i] for k in range(1, 5)])
    d0 = np.deg2rad(dec[j])
    z = np.sqrt(2 / (1 + np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a)))
    return Polygon(
        np.rad2deg(
            np.c_[
                z * np.cos(d) * np.sin(a),
                z * (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a)),
            ]
        )
    )


res = []
for i, j in sorted(
    cKDTree(v.cartesian.xyz.value.T).query_pairs(2 * np.sin(np.deg2rad(2.2)))
):
    a, b = polygon(i, i), polygon(j, i)
    assert a.is_valid and b.is_valid
    with np.errstate(invalid="ignore"):
        common = a.intersection(b).area
    assert np.isfinite(common)
    if common <= 1e-9:
        continue
    res.append(
        [
            i + 1,
            j + 1,
            lat[i] == lat[j],
            abs(lon[i] - lon[j]) > 180,
            sep(ra[i], dec[i], ra[j], dec[j]) / 3600,
            common,
            common / min(a.area, b.area),
        ]
    )
over = pd.DataFrame(
    res, columns="i j same_row seam center_deg overlap_deg2 fraction_of_smaller".split()
)
over.to_csv(T / "grid_overlap.csv.gz", index=False)
print(data[0], data[1], data[-1], len(over), sum(over.seam))
print(
    over.groupby("same_row")[["center_deg", "fraction_of_smaller"]].quantile(
        [0.1, 0.5, 0.9]
    )
)
l = ledger()
a = pd.read_csv(A / "tables/field_night_cadence.csv", dtype={"noon_night": str})
p = pd.read_csv(P / "plans.csv.gz", dtype={"night": str})
p = p[p.field_id.astype(str).str.fullmatch("[0-9]{1,4}")].copy()
p["field_id"] = p.field_id.astype(int)
p["start_utc"] = pd.to_datetime(p.start_utc, utc=True, format="mixed")
p["mode"] = p["mode"].fillna("unset")


def metrics(t, field):
    g = t.sort_values("time").groupby(field)
    n = g.size()
    hours = (g.time.max() - g.time.min()).dt.total_seconds() / 60
    return dict(
        frames=len(t),
        fields=len(n),
        ge3=sum(n >= 3),
        fraction=(n >= 3).mean(),
        gap_min=g.time.diff().dt.total_seconds().median() / 60,
        span3_min=hours[n >= 3].median(),
    )


res = []
for n, b in l.groupby("noon_night"):
    planned = p[p.night == n].copy()
    b = b.copy()
    b["time"] = pd.to_datetime(b.mid_utc, utc=True, format="mixed")
    z = metrics(b, "field_id")
    z["night"] = n
    z["gross_frame_interval_s"] = (
        b.time.sort_values().diff().dt.total_seconds().median()
    )
    z["cadence_groups"] = sum(a.noon_night == n)
    z["cadence_ge3"] = sum((a.noon_night == n) & (a.exposures >= 3))
    if len(planned):
        planned["time"] = planned.start_utc
        z.update({"plan_" + k: v for k, v in metrics(planned, "field_id").items()})
        z["plan_modes"] = "|".join(sorted(set(planned["mode"])))
        z["common_fields"] = len(set(b.field_id) & set(planned.field_id))
    res.append(z)
s = pd.DataFrame(res)
s.to_csv(T / "scheduler_by_night.csv", index=False)
print(s.plan_modes.value_counts())
print(s[s.plan_frames.notna()].median(numeric_only=True))
g = pd.read_parquet(P / "gaia.parquet")
ph = pd.read_csv(P / "photo_fields.csv").drop_duplicates("night")
l["night"] = l.night.astype(int)
air = (
    ph.merge(l[["night", "source_file", "field_altitude_deg"]])
    .set_index("night")
    .field_altitude_deg
)
g["airmass"] = 1 / np.sin(np.deg2rad(g.night.astype(int).map(air)))
gg = []
for k in ["night", "color", "W", "channel", "airmass"]:
    t = g.groupby(
        pd.qcut(g[k], 5, duplicates="drop") if k in ["color", "W", "airmass"] else k,
        observed=True,
    )
    for level, b in t:
        gg.append(
            dict(
                split=k,
                bin=str(level),
                n=len(b),
                dx=b.dx.median(),
                dy=b.dy.median(),
                dm=b.dm.median(),
                scatter=(b.dm.quantile(0.75) - b.dm.quantile(0.25)) / 1.349,
            )
        )
pd.DataFrame(gg).to_csv(T / "gaia_check.csv", index=False)
