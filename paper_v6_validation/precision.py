from pathlib import Path
import pandas as pd, numpy as np, json
from scipy.optimize import least_squares
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

rng = np.random.default_rng(5632)


def spread(z):
    z = np.asarray(z)
    z = z[np.isfinite(z)]
    return np.diff(np.quantile(z, [0.16, 0.84]))[0] / 2 if len(z) >= 5 else np.nan


def ci(d, col, stat=spread):
    if len(d) < 15:
        return np.full(2, np.nan)
    # Crossed cluster multiplier bootstrap, independent night and field factors for both endpoints
    z = d[col].to_numpy()
    ix = np.argsort(z)
    z = z[ix]
    labels = [
        np.unique(d[[key + "1", key + "2"]].values[ix].flatten(), return_inverse=True)[
            1
        ].reshape(-1, 2)
        for key in ["n", "f"]
    ]
    draws = []
    for _ in range(160):
        wt = np.ones(len(d))
        for a in labels:
            u = rng.exponential(size=a.max() + 1)
            wt *= u[a[:, 0]] * np.where(a[:, 0] == a[:, 1], 1, u[a[:, 1]])
        w = np.cumsum(wt)
        v = np.interp(np.array([0.16, 0.50, 0.84]) * w[-1], w, z)
        draws.append((v[2] - v[0]) / 2 if stat == spread else v[1])
    return np.percentile(draws, [2.5, 97.5])


def diagnostic(g):
    diff = g.delta
    comp = g[g.error1.div(g.error2).between(0.8, 1.25)]
    w = spread(diff)
    cc = spread(comp.delta) / np.sqrt(2)
    return dict(
        stars=g.star.nunique(),
        exposures=len(set(g.eid1) | set(g.eid2)),
        nights=len(set(g.n1) | set(g.n2)),
        field_pairs=g.fp.nunique(),
        median=diff.median(),
        half68=w,
        z_median=g.z.median(),
        z_half68=spread(g.z),
        outlier3=(g.z.abs() > 3).mean(),
        comparable=len(comp),
        single=cc,
        formal=np.median(np.sqrt(comp.varsum / 2)) if len(comp) else np.nan,
        crossfit_n=g.cross.notna().sum(),
        crossfit=spread(g.cross),
        offset_n=g.cleaned.notna().sum(),
        matched_raw=spread(g.loc[g.cleaned.notna(), "delta"]),
        cleaned=spread(g.cleaned),
    )


def main(dest):
    l = pd.read_csv("private/exposures.csv").set_index("eid")
    a = pd.read_parquet("private/pairs.parquet")
    assert not a.duplicated(["cls", "star"]).any()
    for j in ["1", "2"]:
        eid = a["eid" + j]
        for key, name in [
            ("n", "night_id"),
            ("f", "field_id"),
            ("sky", "sky_adu"),
            ("seeing", "seeing_arcsec"),
            ("alt", "field_altitude_deg"),
        ]:
            a[key + j] = eid.map(l[name])
        a["air" + j] = 1 / np.sin(np.deg2rad(a["alt" + j]))
    a["fp"] = np.minimum(a.f1, a.f2) * 10000 + np.maximum(a.f1, a.f2)
    a["delta"] = a.mag1 - a.mag2
    a["cross"] = a.check1 - a.check2
    a["varsum"] = a.error1.astype(float) ** 2 + a.error2.astype(float) ** 2
    a["z"] = a.delta / np.sqrt(a.varsum)
    a["pair"] = a.eid1 * 100000 + a.eid2
    a["fold"] = (a["hash"] // 13) % 2
    a = a[a.W.between(12, 20, inclusive="left")].copy()
    a = a.sort_values("star", key=lambda s: pd.util.hash_pandas_object(s, index=False))
    a = a[a.groupby(["cls", "eid1"]).cumcount() < 500]
    a = a[a.groupby(["cls", "eid2"]).cumcount() < 500]
    tr = (
        a[(a.fold == 0) & a.W.between(13, 17.5)]
        .groupby("pair")
        .delta.agg(["median", "size"])
    )
    a["cleaned"] = a.delta - a.pair.map(tr["median"].where(tr["size"] >= 6))
    a.loc[a.fold == 0, "cleaned"] = np.nan
    rows = []
    offset = []
    trends = []
    for typ, g in a.groupby("cls"):
        for k, h in g.groupby(np.floor(g.W * 2) / 2):
            if len(h) < 10:
                continue
            comp = h[h.error1.div(h.error2).between(0.8, 1.25)]
            lo, hi = ci(comp, "delta") / np.sqrt(2)
            low, high = ci(h, "delta")
            rows.append(
                dict(
                    cls=typ,
                    W=k + 0.25,
                    **diagnostic(h),
                    lo=lo,
                    hi=hi,
                    diff_lo=low,
                    diff_hi=high
                )
            )
        z = g[g.W.between(13, 17.5)]
        edges = z.groupby("pair").agg(
            eid1=("eid1", "first"),
            eid2=("eid2", "first"),
            n1=("n1", "first"),
            n2=("n2", "first"),
            f1=("f1", "first"),
            f2=("f2", "first"),
            count=("star", "size"),
            signed=("delta", "median"),
        )
        edges = edges[edges["count"] >= 8].copy()
        edges["shift"] = edges.signed.abs()
        k, ix = np.unique(edges[["eid1", "eid2"]].values.flatten(), return_inverse=True)
        graph = coo_matrix(
            (np.ones(len(edges)), (ix[::2], ix[1::2])), shape=(len(k), len(k))
        )
        train_edges = edges[(edges.n1 % 5 != 0) & (edges.n2 % 5 != 0)]
        medlo, medhi = ci(edges, "shift", np.median)
        offset.append(
            dict(
                cls=typ,
                **diagnostic(z),
                train_abs=train_edges["shift"].median(),
                edges=len(edges),
                components=connected_components(
                    graph, directed=False, return_labels=False
                ),
                common_median=edges["shift"].median(),
                common_p90=edges["shift"].quantile(0.9),
                med_lo=medlo,
                med_hi=medhi,
                median_support=edges["count"].median()
            )
        )
        for var, values in [
            ("color", z.color),
            ("airmass", z.air1 - z.air2),
            ("sky", z.sky1 - z.sky2),
            ("fwhm", z.seeing1 - z.seeing2),
            ("x", z.x1 - z.x2),
            ("y", z.y1 - z.y2),
            ("channel", z.channel1),
            ("color_solar", z.color.between(0.85, 1.1)),
        ]:
            bins = (
                values
                if var in ("channel", "color_solar")
                else pd.qcut(values, 4, duplicates="drop")
            )
            for label, b in z.groupby(bins, observed=True):
                trends.append(
                    dict(
                        cls=typ,
                        quantity=var,
                        bin=label,
                        count=len(b),
                        median=b.delta.median(),
                        scatter=spread(b.delta),
                    )
                )
    curves = pd.DataFrame(rows)
    shifts = pd.DataFrame(offset)
    for frame in [curves, shifts]:
        frame.loc[
            frame.cls != "same", [k for k in ["single", "lo", "hi"] if k in frame]
        ] = np.nan
    curves.to_csv(dest / "precision.csv", index=False)
    shifts.to_csv(dest / "offsets.csv", index=False)
    pd.DataFrame(trends).to_csv(dest / "systematics.csv", index=False)
    # Hold out entire nights. Difference variance fit includes unequal errors.
    z = a[(a.cls == "same") & a.W.between(13, 18.5) & a.cleaned.notna()].copy()
    z["test"] = z.n1 % 5 == 0
    t = z[~z.test]

    def params(x):
        b, c = x
        return np.array(
            [
                spread(g.cleaned / np.sqrt(b * b * g.varsum + 2 * c * c)) - 1
                for _, g in t.groupby(np.floor(t.W))
                if len(g) > 15
            ]
        )

    b, c = least_squares(params, [1, 0.008], bounds=([0.01, 0], [8, 0.1])).x
    val = z[z.test]
    # Estimate per-exposure scatter from same-night star-matched shifts, not night-to-night scatter
    sh = (
        pd.DataFrame(offset).set_index("cls").loc["same", "train_abs"]
        / 0.67449
        / np.sqrt(2)
    )
    sf = (
        pd.DataFrame(offset).set_index("cls").loc["field", "train_abs"]
        / 0.67449
        / np.sqrt(2)
    )
    model = dict(
        field=np.sqrt(max(0, sf**2 - sh**2)),
        scale=b,
        floor=c,
        exposure=sh,
        train=len(t),
        test=len(val),
        held_raw=spread(val.z),
        held_model=spread(
            val.delta / np.sqrt(b * b * val.varsum + 2 * (c * c + sh * sh))
        ),
        held_centered=spread(val.cleaned / np.sqrt(b * b * val.varsum + 2 * c * c)),
    )
    assert min(len(val), len(t)) > 100 and np.isfinite(list(model.values())).all()
    print(model)
    scores = []
    for typ, g in a[(a.n1 % 5 == 0) & a.W.between(13, 18.5)].groupby("cls"):
        pred = np.sqrt(
            b * b * g.varsum
            + 2 * (c * c + sh * sh)
            + 2 * (g.f1 != g.f2) * model["field"] ** 2
        )
        for k, h in g.groupby(np.floor(g.W)):
            scores.append(
                dict(
                    cls=typ,
                    W_low=k,
                    N=len(h),
                    native=spread(h.z),
                    predicted=spread(h.delta / pred.loc[h.index]),
                )
            )
    pd.DataFrame(scores).to_csv(dest / "holdout.csv", index=False)
    Path("private/model.json").write_text(json.dumps(model))
    pd.DataFrame([model]).to_csv(dest / "errors.csv", index=False)


if __name__ == "__main__":
    import sys

    main(Path(sys.argv[1]))
