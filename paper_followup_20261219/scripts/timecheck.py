"""Examine along-motion residuals as a clock diagnostic, never a timestamp correction."""

from annual import *
from astropy.time import Time

l = ledger()
q = match(l, "known_mask15").dropna(subset=["noon_night"]).sort_values("epoch_mjd")
g = q.groupby(K)
dur = (g.epoch_mjd.transform("last") - g.epoch_mjd.transform("first")) * 24
q["vx"] = (
    (
        (g.pred_ra_deg.transform("last") - g.pred_ra_deg.transform("first") + 180) % 360
        - 180
    )
    * 3600
    * np.cos(np.deg2rad(q.pred_dec_deg))
    / dur
)
q["vy"] = (
    (g.pred_dec_deg.transform("last") - g.pred_dec_deg.transform("first")) * 3600 / dur
)
q["speed"] = np.hypot(q.vx, q.vy)
q["seconds"] = 3600 * (q.vx * q.dx + q.vy * q.dy) / q.speed**2
q["perp"] = (q.vx * q.dy - q.vy * q.dx) / q.speed
single = q[(q.night == "20260206") & q.source_file.str.contains("0164_0163")].copy()
single["shifted_0p501"] = np.hypot(
    single.dx - 0.501 * single.vx / 3600, single.dy - 0.501 * single.vy / 3600
)
single[["object_key", "rad", "speed", "shifted_0p501"]].to_csv(
    T / "clock_boundary.csv", index=False
)
print(single[["rad", "speed", "shifted_0p501"]])
b = q[q.speed.between(10, 63) & q.rad.lt(1)].copy()
b["rad_60"] = np.hypot(b.dx - b.vx / 60, b.dy - b.vy / 60)
b["rad_15"] = np.hypot(b.dx - b.vx / 240, b.dy - b.vy / 240)
b["rad_fit"] = np.hypot(
    b.dx - b.vx * b.groupby("noon_night").seconds.transform("median") / 3600,
    b.dy - b.vy * b.groupby("noon_night").seconds.transform("median") / 3600,
)
z = b.groupby("noon_night").agg(
    n=("rad", "size"),
    dt_equiv=("seconds", "median"),
    q25=("seconds", lambda v: v.quantile(0.25)),
    q75=("seconds", lambda v: v.quantile(0.75)),
    across=("perp", "median"),
    oc=("rad", "median"),
    oc15=("rad_15", "median"),
    oc60=("rad_60", "median"),
    oc_fit=("rad_fit", "median"),
)
print(z.loc[["20260103", "20251214", "20251216"]].round(3).to_string())
z.to_csv(T / "clock_sensitivity.csv")
print(z[z.n > 100].dt_equiv.describe())
b[b.noon_night.isin(["20260103", "20251214", "20251216"])].groupby(
    ["noon_night", "source_file"]
).agg(
    n=("rad", "size"),
    mid=("epoch_mjd", "median"),
    seconds=("seconds", "median"),
    perp=("perp", "median"),
).to_csv(
    T / "clock_exposures.csv"
)
# Fixed membership sensitivity only.
k = b[b.noon_night == "20260103"]
print(k.groupby(pd.cut(k.speed, [10, 20, 30, 40, 50, 64])).seconds.median())
