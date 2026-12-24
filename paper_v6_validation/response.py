from sample import *
from scipy.stats import binomtest


def classify(a):
    p = a.P_h
    h = a.ref_h
    a["alias_distance"] = np.min(
        [abs(24 / p - j * 24 / h - k) for j in [0.5, 1, 2] for k in [-1, 1]], axis=0
    )
    a["outcome"] = np.select(
        [
            ~a.selected,
            h.isna(),
            abs(p / h - 1) <= 0.01,
            abs(2 * p / h - 1) <= 0.01,
            a.alias_distance * a.span_d < 0.5,
        ],
        ["unselected", "unknown", "direct", "doubled", "daily"],
        "other",
    )
    a["match"] = a.outcome.isin(["direct", "doubled"])
    a["bin"] = pd.cut(h, [0, 6, 12, 24, np.inf], labels=False).fillna(4).astype(int)
    return a


def summary(z):
    n = len(z)
    k = int(z.match.sum())
    ci = binomtest(k, n).proportion_ci(method="wilson")
    return dict(
        N=n,
        selected=z.selected.sum(),
        **{
            c: (z.outcome == c).sum()
            for c in ["direct", "doubled", "daily", "other", "unknown", "unselected"]
        },
        matched=k,
        fraction=k / n,
        low=ci.low,
        high=ci.high,
        mc_se=np.sqrt((k + 0.5) * (n - k + 0.5) / (n + 1) ** 2 / (n + 2))
    )


def run(o):
    p = pd.read_parquet("private/sample.parquet")
    p[["number", "input_row", "eid", "center_group"]].to_csv(
        o / "points.csv.gz", index=False
    )
    v = pd.read_csv("private/attribution.csv")
    v.to_csv(o / "visits.csv", index=False)
    c = pd.read_csv("private/cohorts.csv").merge(
        pd.read_csv(D / "census/all855.csv")[
            ["number", "other_ref_disagrees", "sources"]
        ]
    )
    c.to_csv(o / "cohorts.csv", index=False)
    r = pd.concat(
        [pd.read_csv("private/" + s + ".csv") for s in ["frozen", "empirical"]]
    )
    a = classify(r.merge(c.drop(columns=["nights", "points"])))
    a["freq"] = 24 / a.P_h
    a["freq_alt"] = 24 / a.alternative_h
    a.to_csv(o / "fits.csv.gz", index=False)
    rows = []
    for mode, g in a.groupby("mode"):
        for k, z in g.groupby("bin"):
            rows.append(dict(mode=mode, bin=k, **summary(z)))
        for k, ids in [
            ("eligible", c.number),
            ("common", c[c.span_choice >= 0].number),
            ("stable", c[c.stable].number),
            ("five", five),
            ("first3_common", a[a["mode"] == "three"].number),
        ]:
            z = g[g.number.isin(ids)]
            if len(z):
                rows.append(
                    dict(
                        mode=mode,
                        bin=k,
                        parent=len(ids),
                        sampling_loss=len(ids) - len(z),
                        **summary(z)
                    )
                )
    pd.DataFrame(rows).to_csv(o / "selection.csv", index=False)
    s = a[a["mode"] == "all"]
    t = s[s.selected]
    assert (s.stable == s.selected).all() and s.ref_h.count() == 542
    assert t.outcome.value_counts().to_dict() == dict(
        doubled=70, direct=9, daily=2, unknown=5
    )
    assert s.groupby("bin").match.sum().tolist() == [38, 34, 7, 0, 0]
    assert len(t[t.scaled_gap < 10]) == 20 and len(v) == 1167
    u = a[a.number.isin(five + [1514, 1557])].copy()
    u = u.merge(
        pd.read_csv("../paper_v4_offline/seven_alias_review.csv")
        .query("peak=='P'")[["number", "odd_p_night"]]
        .rename(columns={"odd_p_night": "frozen_odd_p_night"})
    )
    u[
        [
            "number",
            "mode",
            "selected",
            "ref_h",
            "P_h",
            "sigma_h",
            "freq",
            "alternative_h",
            "freq_alt",
            "delta_bic_next",
            "scaled_gap",
            "family_fraction",
            "frozen_odd_p_night",
            "alias_distance",
        ]
    ].to_csv(o / "seven.csv", index=False)
    w = []
    for k, g in v[v.number.isin(five)].groupby("number"):
        w.append(
            dict(
                number=k,
                nights=len(g),
                points=g.points.sum(),
                extra_nights=sum(g.points > 3),
                one=sum((g.points > 3) & (g.fields == 1)),
                excess=g.excess.sum(),
                hours=g.span_h.max(),
                **{
                    i: g[g.cause == i].excess.sum()
                    for i in ["overlap", "second_cycle", "unassigned"]
                }
            )
        )
    pd.DataFrame(w).to_csv(o / "five.csv", index=False)
    j = classify(
        pd.read_csv("private/sim.csv")
        .merge(pd.read_csv("private/design.csv"), validate="1:1", on=["mode", "number"])
        .rename(columns={"spin": "ref_h"})
    )
    j.to_csv(o / "injections.csv.gz", index=False)
    pd.DataFrame(
        [
            dict(bin=k, amplitude=b, odd=h, **summary(z))
            for (k, b, h), z in j.groupby(["bin", "amplitude", "odd"])
        ]
    ).to_csv(o / "response.csv", index=False)
    print(
        t.chi2_red.median(),
        v.query("points>3").groupby("cause").excess.agg(["size", "sum"]),
    )


if __name__ == "__main__":
    import sys

    run(Path(sys.argv[1]))
