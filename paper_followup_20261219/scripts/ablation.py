"""Fixed-population factorial contrasts. Count the cost in full frames, including unlabeled detections."""

from annual import P, T, ledger
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

v = pd.read_parquet(P / "triples.parquet")
d = pd.read_csv(P / "draw.csv", dtype={"night": str}).rename_axis("field").reset_index()
v = v[
    [
        "sid",
        "mu",
        "mag",
        "hit",
        "step",
        "object_key",
        "noon_night",
        "min_rate",
        "min_obs",
    ]
]
s = pd.read_csv(P / "stages.csv.gz").merge(v, on="sid", validate="m:1")
a = pd.read_csv(P / "costs.csv")
assert pd.read_csv(P / "missing.csv").empty
assert s.groupby("sid").size().eq(6).all()
assert len(a) == 6 * len(d)
s["linked"] = s.stage.eq("recovered")
base = s[s.radius.eq(2) & s.speed.eq(3)].copy()
assert (base.hit == base.linked).all()
assert s.loc[s.hit, "linked"].all()
extra = pd.read_csv(P / "orbit_extra.csv")
assert set(extra.sid) == set(s[s.linked & ~s.hit].sid)
s = s.merge(extra, on="sid", how="left", validate="m:1")
s["passed_fit"] = s.linked & (s.hit | s.fit_ok.eq(True))
s["passed_quality"] = s.linked & (s.hit | s.is_good.eq(True))
s["self_near"] = s.self_distance.lt(s.radius) & s.stage.eq("stationary")
s["gain"] = s.linked & ~s.hit
s["lost"] = ~s.linked & s.hit
s["under5"] = s.mu.lt(5)
s["slow"] = s.mu.lt(10) & s.mag.ge(10) & s.mag.lt(21)
s["short_step"] = s.slow & s.step.lt(2)
s["control"] = s.sid.isin(pd.read_parquet(P / "pairs.parquet").sid_c)
s["matched_short"] = s.short_step & s.sid.isin(pd.read_parquet(P / "pairs.parquet").sid)
s["typical"] = s.mu.ge(10) & s.mu.lt(40) & s.mag.ge(18) & s.mag.lt(19)
s[
    [
        "sid",
        "field",
        "radius",
        "speed",
        "stage",
        "nearest",
        "self_distance",
        "self_near",
        "passed_fit",
        "passed_quality",
    ]
].replace([np.inf], np.nan).to_parquet(
    T / "recovery_by_stage.parquet", compression="zstd", index=False
)
rng = np.random.default_rng(20261219)


def cluster_ci(x):
    n = len(x)
    vals = x.values
    sampled = vals[rng.integers(n, size=(10000, n))].sum(axis=1)
    return np.percentile(sampled[:, 0] / sampled[:, 1], [2.5, 97.5])


out = []
for subset in [
    "all",
    "slow",
    "under5",
    "short_step",
    "matched_short",
    "control",
    "typical",
]:
    z = s if subset == "all" else s[s[subset]]
    for (rad, spd), b in z.groupby(["radius", "speed"]):
        ci = cluster_ci(b.groupby("noon_night").gain.agg(["sum", "size"]))
        out.append(
            dict(
                sample=subset,
                radius=rad,
                speed=spd,
                n=len(b),
                objects=b.object_key.nunique(),
                nights=b.noon_night.nunique(),
                strict=b.linked.sum(),
                fit=b.passed_fit.sum(),
                quality=b.passed_quality.sum(),
                gain=b.gain.sum(),
                loss=b.lost.sum(),
                gain_lo=ci[0],
                gain_hi=ci[1],
                self_match=b.self_near.sum(),
                **b.stage.value_counts().to_dict(),
            )
        )
r = pd.DataFrame(out).fillna(0)
r.to_csv(T / "ablation.csv", index=False)
print(
    r[r["sample"].isin(["under5", "short_step", "matched_short", "all"])][
        ["sample", "radius", "speed", "n", "strict", "quality", "gain", "self_match"]
    ].to_string(index=False)
)
l = ledger()
from annual import sep

edges = []
for i in range(1, 5):
    j = i % 4 + 1
    edges.append(
        sep(
            l[f"l2_corner_{i}_ra"],
            l[f"l2_corner_{i}_dec"],
            l[f"l2_corner_{j}_ra"],
            l[f"l2_corner_{j}_dec"],
        )
        / 3600
    )
l["area"] = (edges[0] + edges[2]) * (edges[1] + edges[3]) / 4
f = d.merge(
    l[["night", "source_file", "area"]],
    left_on=["night", "f0"],
    right_on=["night", "source_file"],
    validate="1:1",
)
assert len(f) == len(d) and f.area.between(7, 10).all()
a = a.merge(
    f[["field", "night", "area", "quarter", "density"]], on="field", validate="m:1"
)
a["d_total"] = a.total - a.field.map(
    a[a.radius.eq(2) & a.speed.eq(3)].set_index("field").total
)
rows = []
for (rad, spd), b in a.groupby(["radius", "speed"]):
    lo, hi = cluster_ci(b.groupby("night").shifted.agg(["sum", "size"]))
    rows.append(
        dict(
            radius=rad,
            speed=spd,
            fields=len(b),
            frames=3 * len(b),
            area=b.area.sum(),
            extra_per_frame=b.d_total.sum() / 3 / len(b),
            extra_per_field_deg2=b.d_total.sum() / b.area.sum(),
            shift_per_field_lo=lo,
            shift_per_field_hi=hi,
            **b[
                [
                    "total",
                    "shifted",
                    "duplicates",
                    "cap",
                    "pure",
                    "mixed",
                    "ambiguous",
                    "incomplete",
                    "seconds",
                    "d_total",
                ]
            ]
            .sum()
            .to_dict(),
        )
    )
pd.DataFrame(rows).to_csv(T / "ablation_cost.csv", index=False)
a[a.radius.eq(2) & a.speed.eq(3)].groupby("quarter").agg(
    groups=("field", "size"),
    nights=("night", "nunique"),
    median_mask_rows=("density", "median"),
    median_total=("total", "median"),
).to_csv(T / "field_coverage.csv")
fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.2), layout="constrained")
for speed, mark, color in [(3, "o-", "#145783"), (1, "s--", "#b25b26")]:
    for ax, sub, col, ylab in [
        (
            axes[0],
            r[r["sample"] == "under5"],
            "quality",
            "Quality-passing target-nights",
        ),
        (axes[1], pd.DataFrame(rows), "total", "All linear chains"),
    ]:
        b = sub[sub.speed == speed].sort_values("radius", ascending=False)
        ax.plot(
            ["2″", "1″", "Off"], b[col], mark, color=color, label=f"{speed}″/h floor"
        )
        ax.set_xlabel("Stationary-source radius")
        ax.set_ylabel(ylab)
        ax.grid(axis="y", alpha=0.2)
axes[0].legend(frameon=False)
axes[0].set_title("Predicted motion 3–5″/h")
axes[1].set_title("Full fields, all speeds")
fig.savefig("figures/ablation.pdf")
