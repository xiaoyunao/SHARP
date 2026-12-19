"""Paired recovery, conditional on detections. Slow targets contribute equally, not pairs."""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from annual import P, T

rng = np.random.default_rng(327)
u = pd.read_parquet(P / "triples.parquet")
u = u[u.mag.ge(10) & u.mag.lt(21) & u.mu.lt(40)].copy()
s = u[u.mu < 10].copy()
c = u[u.mu >= 10].copy()
cols = ["noon_night", "f0", "f1", "f2", "mag", "hit", "object_key", "sid"]
p = s.merge(c[cols], on=["noon_night", "f0", "f2"], suffixes=("", "_c"))
p["dm"] = abs(p.mag - p.mag_c)
p["exact"] = p.f1 == p.f1_c
p = p[p.dm <= 0.50]
bins = [0, 2, 2.5, 3, 4, 5, np.inf]
names = ["<2", "2–2.5", "2.5–3", "3–4", "4–5", "≥5"]


def ci(x, group):
    g = x.groupby(group).diff_pp.agg(["sum", "size"]).values
    n = len(g)
    # 10,000 draws with replacement of entire clusters, fixed matches.
    out = []
    for _ in range(50):
        a = g[rng.integers(n, size=(200, n))].sum(axis=1)
        out.extend(a[:, 0] / a[:, 1])
    return np.percentile(out, [2.5, 97.5])


def compare(a, label, metric="step", strat=True):
    v = (
        a.groupby("sid")
        .hit_c.agg(control="mean", pairs="size")
        .join(s.set_index("sid"))
    )
    v["bin"] = pd.cut(v[metric], bins, right=False, labels=names) if strat else "all"
    v["diff_pp"] = 100 * (v.hit - v.control)
    out = []
    for k, b in v.groupby("bin", observed=True):
        cc = a[a.sid.isin(b.index)]
        out.append(
            [
                label,
                k,
                len(b),
                b.hit.sum(),
                b.hit.mean(),
                b.control.sum(),
                b.control.mean(),
                b.object_key.nunique(),
                b.noon_night.nunique(),
                len(cc),
                cc.sid_c.nunique(),
                cc.object_key_c.nunique(),
                b.diff_pp.mean(),
                *ci(b, "noon_night"),
                *ci(b, "object_key"),
            ]
        )
    return pd.DataFrame(
        out,
        columns="selection bin n hits rate control_equivalent_hits control_rate objects nights pairs controls control_objects delta_pp night_lo night_hi target_lo target_hi".split(),
    )


base = p[p.dm <= 0.25]
exact = base[base.exact]
print(len(s), len(base), base.sid.nunique(), base.sid_c.nunique(), len(exact))
print(
    "timestamp uniqueness",
    u.groupby(["noon_night", "t0"]).f0.nunique().max(),
    u.groupby(["noon_night", "t2"]).f2.nunique().max(),
)
a = compare(base, "endpoints")
b = compare(exact, "identical triplet")
d = compare(exact, "minimum predicted step", "min_pred")
print(pd.concat([a, b]).round(4).to_string(index=False))
pd.concat([a, b, d]).to_csv(T / "matched_three_exposures.csv", index=False)
rows = []
for name, m in [("endpoints", p), ("triplets", p[p.exact])]:
    for dm in [0.1, 0.25, 0.5]:
        r = m[m.dm <= dm]
        rows.append(compare(r, f"{name} dmag<={dm}", strat=False))
    r = m[m.dm <= 0.25]
    for label, select in [
        ("span 50-90", r.span.between(50, 90)),
        ("3-3.5", r.mu.lt(3.5)),
        ("3.5-4", r.mu.ge(3.5) & r.mu.lt(4)),
        ("same field three visits", r.same_label & r.visits.eq(3)),
        ("step<2", r.step < 2),
    ]:
        rows.append(compare(r[select], name + " " + label, strat=False))
pd.concat(rows).to_csv(T / "matched_sensitivity.csv", index=False)
s["matched"] = s.sid.isin(base.sid)
s["triple"] = s.sid.isin(exact.sid)
s["extra_visits"] = s.visits > 3
s["near_floor"] = s.min_rate < 3
s["under2"] = s.min_obs < 2
s["bin"] = pd.cut(s.step, bins, right=False, labels=names)
for split, name in [
    (["matched", "triple"], "control_selection"),
    (["bin", "hit"], "segment_diagnostics"),
]:
    s.groupby(split, observed=True).agg(
        n=("sid", "size"),
        hits=("hit", "sum"),
        objects=("object_key", "nunique"),
        nights=("noon_night", "nunique"),
        med_mag=("mag", "median"),
        med_mu=("mu", "median"),
        med_span=("span", "median"),
        gap1=("gap0", "median"),
        gap2=("gap1", "median"),
        min_obs=("min_obs", "median"),
        min_pred=("min_pred", "median"),
        min_seeing_units=("min_seeing_units", "median"),
        near_floor=("near_floor", "sum"),
        under2=("under2", "sum"),
        extra_visits=("extra_visits", "sum"),
        same_field=("same_label", "sum"),
    ).to_csv(T / (name + ".csv"))
base[["sid", "sid_c", "dm", "exact"]].to_parquet(P / "pairs.parquet")
s[
    [
        "sid",
        "gap0",
        "gap1",
        "pred0",
        "pred1",
        "obs0",
        "obs1",
        "r0",
        "r1",
        "r2",
        "min_rate",
        "min_seeing_units",
        "same_label",
        "visits",
        "hit",
        "matched",
        "triple",
    ]
].to_parquet(T / "slow_segments.parquet", compression="zstd")
fig, axes = plt.subplots(
    2,
    2,
    figsize=(9, 5.8),
    sharex=True,
    sharey="row",
    height_ratios=[1.5, 1],
    layout="constrained",
)
for j, (data, title) in enumerate(
    [(a, "Same first and last exposures"), (b, "Same three exposures")]
):
    x = np.arange(6)
    ax = axes[0, j]
    ax.set_title(title, pad=10)
    ax.plot(x, 100 * data.control_rate, "o-", color="#b65a25", label="Faster controls")
    ax.plot(x, 100 * data.rate, "s-", color="#165c87", label="Slow targets")
    for i, v in data.iterrows():
        ax.text(i, 95, str(v.n), ha="center", fontsize=8, color="#525b66")
    ax.set_ylim(-2, 104)
    ax.legend(frameon=False, loc="lower right")
    ax = axes[1, j]
    ax.axhline(0, color=".4", lw=0.9)
    ax.errorbar(
        x,
        data.delta_pp,
        [data.delta_pp - data.night_lo, data.night_hi - data.delta_pp],
        fmt="o",
        capsize=3,
        color="#165c87",
    )
    ax.set_xticks(x, names, fontsize=9)
    ax.set_xlabel("Half the predicted end-to-end distance (arcsec)", fontsize=10)
for ax in axes.flat:
    ax.grid(axis="y", alpha=0.2)
    ax.spines[["right", "top"]].set_visible(False)
axes[0, 0].set_ylabel("Linked (%)")
axes[1, 0].set_ylabel("Difference (pp)")
fig.savefig("figures/paired_recovery.pdf")
