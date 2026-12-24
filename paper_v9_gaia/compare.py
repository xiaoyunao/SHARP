from periods import D, sample, trials
import pandas as pd, numpy as np, inspect, itertools, sys
from pathlib import Path
import period_core as pc
from types import SimpleNamespace


def odd(t, y, n, f, e):
    L = np.diag(1 / e)
    X = L @ pc.design(t, n, f / 2, 4)[0]
    Z = X[:, list(range(X.shape[1] - 8)) + [-6, -5, -2, -1]]
    G = X @ np.linalg.pinv(X)
    H = Z @ np.linalg.pinv(Z)
    a = L @ y
    b = H @ a
    u = a - b
    ix = np.unique(n // 10000 if n.max() > 1e10 else n, return_inverse=True)[1]
    m = ix.max()
    rng = np.random.default_rng(749)
    signs = (
        np.array(list(itertools.product([-1, 1], repeat=m)))
        if m <= 13
        else rng.choice([-1, 1], (8192, m))
    )
    w = b + u * np.c_[np.ones(len(signs)), signs][:, ix]

    def stat(v):
        return np.sum((v @ (G - H)) ** 2, axis=-1) / np.sum((v - v @ G) ** 2, axis=-1)

    return (stat(w) >= stat(a) - 1e-9).mean()


def reference(tag):
    a = pd.read_csv(f"tables/{tag}_fits.csv.gz")
    a = a[a["mode"] == "all"]
    ref = pd.read_csv(D / "census/all855.csv")
    cols = "survey2026 damit_h partial2026 lcdb_spinaxis lcdb_summary sbdb_period_h tess2025 ztf_tess2024 lcdb_details lcdb_ambiguous".split()
    keys = "number ref_h ref_source mp3c mp3c_url retrieved_utc LCDB_U".split() + cols
    s = a.merge(ref[keys], on="number", validate="1:1")
    assert len(s) == len(a)

    def values(row):
        return next(
            (
                (c, float(v))
                for c in cols
                for v in str(row[c]).split("|")
                if v not in ("nan", "entry", "") and float(v) > 0
            ),
            ("none", np.nan),
        )

    h = s.apply(values, axis=1)
    assert (s.ref_source == h.str[0]).all() and np.allclose(
        s.ref_h, h.str[1], equal_nan=True
    )
    s["fractional_error"] = np.minimum(
        abs(s.P_h / s.ref_h - 1), abs(2 * s.P_h / s.ref_h - 1)
    )
    s["recovered"] = s.selected & (s.fractional_error <= 0.01)
    s["bin"] = pd.cut(s.ref_h, [0, 12, 24, np.inf])
    s.to_csv(f"tables/{tag}_references.csv", index=False)
    print(s.groupby("bin").recovered.agg(["size", "sum"]))
    print(
        "mismatch",
        s[s.selected & ~s.recovered][["number", "P_h", "ref_h", "mp3c"]].to_string(
            index=False
        ),
    )
    return s


def extended(d, tag, k, mode):
    r = trials.process(("all", k, d))
    f = 24 / r["P_h"]
    t = d.emit.values - d.emit.min()
    y, e, n = (
        d.mag_aper4.values.astype(float),
        d.err.values.astype(float),
        d.night_id.values,
    )
    ns = dict(trials.refit.__dict__, diagnostic=omissions)
    code = inspect.getsource(trials.refit.run).replace(
        "g=best.frequency",
        "g=best.frequency\n        diagnostic.append(dict(number=r.number,removed=label,cpd=g,h=24/g,delta_T=(g-f)*T))",
    )
    start = len(omissions)
    exec(code, ns)
    r.update(ns["run"]((SimpleNamespace(**r), d)))
    for o in omissions[start:]:
        o.update(series=mode, sample=tag)
    q = pc.fit(t, y, e, n, 24 / r["double_h"], 4)
    design = pc.design

    def period_error(q):
        X = design(t, n, q.frequency, q.order)[0]
        g = 2 * np.pi * t * q.frequency
        grad = sum(
            2 * np.pi * t * j * (-u * np.sin(j * g) + v * np.cos(j * g))
            for j, (u, v) in enumerate(q.coefficients[-2 * q.order :].reshape(-1, 2), 1)
        )
        J = np.column_stack([X, grad]) / e[:, None]
        return (
            24
            / q.frequency**2
            * np.sqrt(
                np.linalg.inv(J.T @ J)[-1, -1] * max(1, q.chi2 / (len(t) - J.shape[1]))
            )
        )

    long_err = period_error(q)
    r.update(
        sample=tag,
        series=mode,
        fields=d.field_id.nunique(),
        long_h=r["double_h"],
        long_err=long_err,
        odd_p=odd(t, y, n, f, e),
        cpd=f,
        cv_ratio=r["cv_conditional_rmse_mag"] / r["cv_null_rmse_mag"],
    )
    print(
        tag,
        k,
        mode,
        *[
            round(r[a], 6)
            for a in [
                "P_h",
                "long_h",
                "alternative_h",
                "delta_bic_next",
                "odd_p",
                "family_fraction",
            ]
        ],
        r["selected"],
    )
    if k == 159781:
        psf = (
            pd.read_csv("inputs/five_point_review.csv")
            .set_index("input_row")
            .loc[d.input_row, "psf_on_aper4"]
            .values
        )
        assert np.isfinite(psf).all()
        h, b = [
            pc.refine(t, psf, e, n, 24 / r[name], 0.45 / np.ptp(t))[0]
            for name in ["P_h", "alternative_h"]
        ]
        r["PSF_gap"] = b.bic - h.bic
    if mode == "corrected":
        t2 = pc.fit(t, y, e, n, f)
        X = design(t, n, f)[0][:, :-4]
        null = np.sum(
            ((y - X @ np.linalg.lstsq(X / e[:, None], y / e, rcond=None)[0]) / e) ** 2
        )
        grid = np.linspace(f - 1.38, f + 1.38, 1401)
        power = 1 - np.array([pc.fit(t, y, e, n, h).chi2 for h in grid]) / null
        powers.append(pd.DataFrame(dict(number=k, f=grid, power=power)))
        epochs.append(
            d.assign(
                field=d.field_id,
                phase=(t * q.frequency) % 1,
                order4=y - q.residual,
                order2=y - t2.residual,
            )[
                "number input_row eid night_id field utc emit W correction mag_aper4 magerr_aper4 err phase order2 order4".split()
            ]
        )
        phase = np.linspace(0, 1, 1001)
        curves.append(
            pd.DataFrame(
                dict(
                    number=k,
                    phase=phase,
                    order4=design(phase, np.zeros(len(phase)), 1, 4)[0][:, 1:]
                    @ q.coefficients[-8:],
                )
            )
        )
    return r


omissions = []
before = reference("before")
after = reference("after")
extra = set(after.number[after.selected & ~after.recovered & after.ref_h.notna()]) | {
    1514,
    1557,
    49427,
    5101,
    41056,
}
quality = pd.read_csv("seven/quality.csv", float_precision="round_trip").set_index(
    "input_row"
)
for tag, s in [("before", before), ("after", after)]:
    points = pd.read_parquet(f"private/{tag}_points.parquet")
    results = []
    epochs = []
    powers = []
    curves = []
    for k in sample.five + sorted(extra):
        d = points[points.number == k].sort_values("utc").copy()
        if d.empty:
            continue
        r = extended(d, tag, k, "native")
        results.append(r)
        if k not in sample.five:
            continue
        a = quality.loc[d.input_row]
        assert (
            np.array_equal(a.eid, d.eid)
            and np.array_equal(a.number, d.number)
            and np.allclose(a.W, d.mag_aper4, rtol=0, atol=2e-6)
        )
        d["W"] = d.mag_aper4
        d["correction"] = a.correction.values
        for col in ["mag_aper4", "Mag_Aper3", "Mag_Aper5"]:
            d[col] = d[col] + d.correction
        assert np.allclose(d.mag_aper4, a.corrected, atol=2e-6, rtol=0)
        results.append(extended(d, tag, k, "corrected"))
    z = pd.DataFrame(results)
    z.to_csv(f"tables/{tag}_diagnostics.csv", index=False)
    e = pd.concat(epochs)
    g = e.groupby(["number", "night_id"]).agg(
        n=("eid", "size"), fields=("field", "nunique"), range_mag=("correction", np.ptp)
    )
    g.to_csv(f"tables/{tag}_night.csv")
    print(g.groupby("fields").range_mag.agg(["median", "size"]))
    if tag == "after":
        e.to_csv("plot/data/illustrated_epochs.csv", index=False)
        z[z.series == "corrected"].to_csv("plot/data/illustrated_fits.csv", index=False)
        pd.concat(powers).to_csv("plot/data/power.csv.gz", index=False)
        pd.concat(curves).to_csv("plot/data/curves.csv.gz", index=False)
pd.DataFrame(omissions).to_csv("tables/omissions.csv", index=False)
