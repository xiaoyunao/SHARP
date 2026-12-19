"""Compare sidereal-time telemetry and the equivalent timing residual, without applying it."""

from annual import *
import astropy.units as units
from astropy.time import Time
from astropy.utils import iers
import matplotlib.pyplot as plt

raw = pd.read_csv(P / "raw_sample.csv", dtype={"night": str})
q = raw.merge(
    ledger()[["night", "noon_night", "file_name"]],
    left_on=["night", "file"],
    right_on=["night", "file_name"],
    validate="1:1",
)
with iers.earth_orientation_table.set(iers.IERS_A.open(str(I / "paper_iers.all"))):
    t = Time(q.expsta.to_numpy(str), format="isot", scale="utc")
    for kind in ["mean", "apparent"]:
        lst = t.sidereal_time(kind, longitude=117.575 * units.deg).hour
        q[kind] = ((q.lst - lst + 12) % 24 - 12) * 3600 / 1.0027379
q["delta_duration"] = (
    Time(q.expend.to_numpy(str), format="isot", scale="utc") - t
).sec - q.duration
print(
    "raw",
    len(q),
    q.site.value_counts(),
    q.noon_night.nunique(),
    q.delta_duration.abs().max(),
)
summary = q.groupby("noon_night").agg(
    nraw=("file", "size"),
    site=("site", "first"),
    nx=("nx", "median"),
    ny=("ny", "median"),
    LST_mean=("mean", "median"),
    LST_apparent=("apparent", "median"),
    max_duration_difference=("delta_duration", lambda t: t.abs().max()),
)
n = (
    pd.read_csv(T / "clock_sensitivity.csv", dtype={"noon_night": str})
    .set_index("noon_night")
    .join(summary)
)
n.to_csv(T / "lst_diagnostic.csv")
print(n.loc["20251225":"20260107", ["dt_equiv", "LST_mean", "LST_apparent"]].round(2))
print(n[["dt_equiv", "LST_mean", "LST_apparent"]].corr())
fig, axes = plt.subplots(2, 1, figsize=(8.8, 4.8), layout="constrained", sharex=True)
for ax, key, title in zip(
    axes,
    ["dt_equiv", "LST_apparent"],
    [
        "Moving targets, equivalent time displacement",
        "Recorded LST minus apparent LST at header start",
    ],
):
    dates = pd.to_datetime(n.index)
    ax.axhline(0, color=".7", lw=1)
    ax.scatter(dates, n[key], s=10, color="#165c87")
    ax.axvline(pd.Timestamp("2026-01-05"), color="#b65a25", ls="--", lw=1)
    ax.set_ylabel("Seconds")
    ax.set_title(title, fontsize=10)
fig.savefig("figures/clock_diagnostic.pdf")
