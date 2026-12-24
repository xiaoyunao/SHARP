from model import *
from precision import ci, spread
from scipy.optimize import least_squares


def sample():
    a = pd.read_parquet("private/pairs.parquet")
    assert not a.duplicated(["cls", "star"]).any()
    for j in "12":
        for col, name in zip(
            ["n", "f", "t", "s", "h", "alt"],
            ["night_id", "field_id", "mjd", "seeing_arcsec", "sky_adu", "field_altitude_deg"],
        ):
            a[col + j] = a["eid" + j].map(l[name])
    a["delta"] = a.mag1 - a.mag2
    a["pair"] = a.eid1 * 100000 + a.eid2
    a["fp"] = np.minimum(a.f1, a.f2) * 10000 + np.maximum(a.f1, a.f2)
    a["var"] = a.error1.astype(float) ** 2 + a.error2.astype(float) ** 2
    a["split"] = a["hash"] % 5
    a = a[a.W.between(12, 20, inclusive="left")].copy()
    a = a.sort_values("star", key=lambda s: pd.util.hash_pandas_object(s, index=False))
    for j in "12":
        a = a[a.groupby(["cls", "eid" + j]).cumcount() < 500]
    assert (a.t1 < a.t2).all()
    a["hold"] = np.select(
        [
            np.minimum(a.n1, a.n2) >= 20260901,
            ((a.n1 % 5 == 0) & (a.n2 % 5 == 0)),
            ((a.f1 % 5 == 0) & (a.f2 % 5 == 0)),
        ],
        ["late", "night", "field"],
        "other",
    )
    return a


def apply(a, m):
    for name in m:
        a[name] = predict(a.x1, a.y1, m, name) - predict(a.x2, a.y2, m, name)
    a["after"] = a.delta - a.smoothnative
    return a


def metrics(b, key, typ, sub, level, interval=False, minimum=8):
    v = b[key]
    z = v / np.sqrt(b["var"])
    e = b.groupby("pair").agg(
        n1=("n1", "first"),
        n2=("n2", "first"),
        f1=("f1", "first"),
        f2=("f2", "first"),
        N=("star", "size"),
        shift=(key, "median"),
    )
    e = e[e.N >= minimum].copy()
    e["abs"] = abs(e["shift"])
    low, hi = ci(e, "abs", np.median) if interval else (np.nan, np.nan)
    return dict(
        cls=typ,
        split=sub,
        model=key,
        support=minimum,
        level=level,
        stars=b.star.nunique(),
        fields=b.fp.nunique(),
        nights=len(set(b.n1) | set(b.n2)),
        edges=len(e),
        median=v.median(),
        width=spread(v),
        z68=spread(z),
        tail=(abs(z) > 3).mean(),
        common=e["abs"].median(),
        p90=e["abs"].quantile(0.9),
        lo=low,
        hi=hi,
    )


def analyze(m):
    a = apply(sample(), m)
    z = a[a.W.between(13, 17.5)].copy()
    tr = z[((z["hash"] // 13) % 2) == 0].groupby("pair").delta.agg(["size", "median"])
    test = z[(z.cls == "field") & ((z["hash"] // 13) % 2 == 1)].copy()
    test["clean"] = test.delta - test.pair.map(tr["median"].where(tr["size"] >= 6))
    test = test.dropna(subset=["clean"])
    assert len(test) == 13021
    print(len(test), spread(test.delta), spread(test.clean))
    held = z[z.split >= 3].copy()
    assert not set(held.star) & set(z.loc[z.split < 2, "star"])
    for name in m:
        held["minus_" + name] = held.delta - held[name]
    rows = []
    trends = []
    maps = []
    singles = []
    for k, b in z.groupby("cls"):
        for key in ["delta", "after"]:
            rows.append(metrics(b, key, k, "all", "benchmark", True))
        if k == "field":
            for col in ["x", "y"]:
                for v, g in b.groupby(pd.qcut(b[col + "1"] - b[col + "2"], 4), observed=True):
                    trends.append(
                        dict(
                            cls=k,
                            axis=col,
                            group=str(v),
                            N=len(g),
                            raw=g.delta.median(),
                            corrected=g.after.median(),
                        )
                    )
    for k, b in held.groupby("cls"):
        for name in [
            "delta",
            "after",
            "minus_smoothgrowth",
            "minus_smoothlarge",
            "minus_smoothpixel",
            "minus_stepsnative",
        ]:
            rows.append(metrics(b, name, k, "new_stars", "blind", True))
        for sub, f in [
            ("night", (b.n1 % 5 == 0) & (b.n2 % 5 == 0)),
            ("late", np.minimum(b.n1, b.n2) >= 20260901),
            ("field", (b.f1 % 5 == 0) & (b.f2 % 5 == 0)),
            ("solar", b.color.between(0.85, 1.1)),
            ("strict", (b.amp < 0.025) & (b.error1 < 0.04) & (b.error2 < 0.04)),
            ("core", ((b.x1 - 4608) ** 2 + (b.y1 - 4616) ** 2 < 3000**2)),
            ("reverse", b.f1 > b.f2),
            ("forward", b.f1 < b.f2),
        ]:
            for name in ["delta", "after"]:
                if f.sum() > 20:
                    rows.append(metrics(b[f], name, k, sub, "blind", True))
        for axis, val in [
            ("dx", b.x1 - b.x2),
            ("dy", b.y1 - b.y2),
            ("time_min", (b.t2 - b.t1) * 1440),
            ("sky", b.h1 - b.h2),
            ("fwhm", b.s1 - b.s2),
            ("color", b.color),
            ("W", b.W),
            ("altitude", b.alt1 - b.alt2),
            ("amp_pair", b.channel1 * 100 + b.channel2),
        ]:
            for label, g in b.groupby(
                val if axis == "amp_pair" else pd.qcut(val, 4, duplicates="drop"), observed=True
            ):
                if len(g) > 20:
                    trends.append(
                        dict(
                            cls=k,
                            axis=axis,
                            group=str(label),
                            N=len(g),
                            raw=g.delta.median(),
                            corrected=g.after.median(),
                            raw68=spread(g.delta),
                            after68=spread(g.after),
                        )
                    )
        bins = [(b.x1 // 768).astype(int), (b.y1 // 770).astype(int)]
        for (x, y), g in b.groupby(bins):
            maps.append(
                dict(cls=k, x=x, y=y, N=len(g), native=g.delta.median(), after=g.after.median())
            )
    for w in [14.25, 16.25, 18.25]:
        b = a[
            (a.cls == "same")
            & (a.split >= 3)
            & (abs(a.W - w) < 0.25)
            & (a.error1 / a.error2).between(0.8, 1.25)
        ]
        for name in ["delta", "after"]:
            lo, hi = ci(b, name) / np.sqrt(2)
            singles.append(
                dict(W=w, N=len(b), model=name, single=spread(b[name]) / np.sqrt(2), lo=lo, hi=hi)
            )
    stats = pd.DataFrame(rows)
    assert stats.query("level=='benchmark' and model=='delta'").edges.tolist() == [
        1020,
        1405,
        1707,
        2181,
    ]
    for d, n in [(rows, "repeat"), (trends, "trends"), (maps, "maps"), (singles, "singles")]:
        pd.DataFrame(d).to_csv("tables/" + n + ".csv", index=False)
    t = a[(a.split == 2) & a.W.between(13, 18.5)].copy()

    def fit(v):
        aa, bb, ff = v
        return [
            spread(b.after / np.sqrt(aa**2 * b["var"] + 2 * bb**2 + 2 * ff**2 * (k == "field")))
            - 1
            for (k, w), b in t[t.cls.isin(["same", "field"])].groupby(["cls", np.floor(t.W)])
            if len(b) > 50
        ]

    sol = least_squares(fit, [1, 0.01, 0.04], bounds=([0.1, 0, 0], [3, 0.15, 0.25])).x
    print("noise", sol)
    pd.DataFrame([sol], columns=["scale", "floor", "field"]).to_csv(
        "tables/noise.csv", index=False
    )
    for k, b in held.groupby("cls"):
        print(
            k,
            len(b),
            spread(b.delta),
            spread(b.after),
            spread(
                b.after
                / np.sqrt(
                    sol[0] ** 2 * b["var"] + 2 * sol[1] ** 2 + 2 * sol[2] ** 2 * (b.f1 != b.f2)
                )
            ),
        )


if __name__ == "__main__":
    analyze(json.load(open("tables/model.json")))
