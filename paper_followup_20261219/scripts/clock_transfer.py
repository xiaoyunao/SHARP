"""Independent telemetry sensitivity. Do not infer an absolute shutter time."""

from annual import *
import matplotlib.pyplot as plt

l = ledger()
q = match(l, "known_mask15").dropna(subset=["noon_night"]).sort_values("epoch_mjd")
tele = pd.read_csv(T / "lst_diagnostic.csv", dtype={"noon_night": str}).set_index(
    "noon_night"
)
# Median apparent LST offset in the first three weeks after the discontinuity.
ref = tele.loc["20260105":"20260125", "LST_apparent"].median()
q["shift"] = q.noon_night.map(tele.LST_apparent) - ref
g = q.groupby(K)
dt = (g.epoch_mjd.transform("last") - g.epoch_mjd.transform("first")) * 24
east = (
    (
        (g.pred_ra_deg.transform("last") - g.pred_ra_deg.transform("first") + 180) % 360
        - 180
    )
    * 3600
    * np.cos(np.deg2rad(q.pred_dec_deg))
    / dt
)
north = (
    (g.pred_dec_deg.transform("last") - g.pred_dec_deg.transform("first")) * 3600 / dt
)
q["speed"] = np.hypot(east, north)
q["shifted"] = np.hypot(
    q.dx - east * q["shift"] / 3600, q.dy - north * q["shift"] / 3600
)
q["complete"] = q["shifted"].notna() & q.speed.between(3, 63)
q["old1"] = q.rad.le(1)
q["new1"] = q.shifted.le(1)
q["new15"] = q.shifted.le(1.5)
q["add"] = ~q.old1 & q.new1
q["drop"] = q.old1 & ~q.new1
q["shifted_exceeds_margin"] = abs(q["shift"]) * q.speed > 1800
v = q[q.complete].copy()
s = v.groupby("noon_night").agg(
    n=("rad", "size"),
    dt=("shift", "first"),
    old1=("old1", "sum"),
    new1=("new1", "sum"),
    added=("add", "sum"),
    dropped=("drop", "sum"),
    outside_revised15=("new15", lambda v: sum(~v)),
    median_before=("rad", "median"),
    median_after=("shifted", "median"),
    uncertain_outer=("shifted_exceeds_margin", "sum"),
)
s.to_csv(T / "time_sensitivity_by_night.csv")
print("reference", ref)
print(
    s.loc[["20251214", "20251216", "20260103", "20260104", "20260105"]]
    .round(3)
    .to_string()
)
v["interval"] = np.select(
    [v.noon_night < "20260105", v.noon_night <= "20260125"],
    ["pre", "reference"],
    default="later",
)
r = v.groupby("interval").agg(
    n=("rad", "size"),
    nights=("noon_night", "nunique"),
    objects=("object_key", "nunique"),
    old1=("old1", "sum"),
    new1=("new1", "sum"),
    added=("add", "sum"),
    dropped=("drop", "sum"),
    before=("rad", "median"),
    after=("shifted", "median"),
    exceed_margin=("shifted_exceeds_margin", "sum"),
)
print(r.round(4).to_string())
r.to_csv(T / "time_sensitivity.csv")
# Measure consequences for the published paired-curve denominator by period, without applying shifts.
p = pd.read_parquet(P / "pairs.parquet")
u = pd.read_parquet(P / "triples.parquet").set_index("sid")
p = p[p.exact].copy()
p["c_hit"] = p.sid_c.map(u.hit)
b = p.groupby("sid").c_hit.mean().to_frame().join(u)
b["phase"] = np.where(b.noon_night < "20260105", "pre", "later")
b["disp"] = pd.cut(b.step, [0, 2, 2.5, 3, 4, 5, np.inf], right=False)
sel = b.groupby(["phase", "disp"], observed=True).agg(
    n=("hit", "size"),
    nights=("noon_night", "nunique"),
    hits=("hit", "sum"),
    linked=("hit", "mean"),
    control=("c_hit", "mean"),
)
sel.to_csv(T / "paired_by_clock_epoch.csv")
print(sel.iloc[[0, 6]])
fig, ax = plt.subplots(1, 2, figsize=(8.5, 3.3), layout="constrained")
for phase, color in [("pre", "#b65a25"), ("later", "#165c87")]:
    sub = s[(s.index < "20260105") == (phase == "pre")]
    ax[0].scatter(sub.median_before, sub.median_after, s=12, alpha=0.8, color=color)
    sub = sel.loc[phase]
    ax[1].plot(
        np.arange(6),
        (sub.linked - sub.control) * 100,
        "o-",
        label="Through Jan 4" if phase == "pre" else "From Jan 5",
        color=color,
    )
ax[0].plot([0.12, 0.63], [0.12, 0.63], ":", color=".5")
ax[0].set(
    xlabel="Original nightly median O−C (arcsec)", ylabel="Trial median O−C (arcsec)"
)
ax[1].axhline(0, c=".6", lw=0.7)
ax[1].set_xticks(range(6), ["<2", "2–2.5", "2.5–3", "3–4", "4–5", "≥5"], fontsize=9)
ax[1].set(
    xlabel="Half end-to-end distance (arcsec)",
    ylabel="Slow − control (percentage points)",
)
ax[1].legend(frameon=False, fontsize=9)
fig.savefig("figures/timing_sensitivity.pdf")
