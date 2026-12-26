import os, time, pickle, sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np, pandas as pd
from lock import lock, sha
from models import Model, NS, error, G, law, K, validate, waves, phase_gap
import period_core as pc, trials, refit
from sample import five

CACHE = Path("cache")


def cheap(r):
    checks = dict(
        interior=not r["edge"],
        null=r["delta_bic_null"] > 25,
        rival=r["delta_bic_next"] >= 10,
        gap=r["phase_gap"] < 0.2,
        amplitude=r["amplitude_mag"] > 3 * r["rms_mag"],
        apertures=r["aperture_fractional_difference"] <= 0.2,
    )
    return [k for k, v in checks.items() if not v]


def classify(r):
    r["cv_ratio"] = (
        r["cv_conditional_rmse_mag"] / r["cv_null_rmse_mag"]
        if r["cv_nights"]
        else np.nan
    )
    cond = r["cv_nights"] >= 0.9 * r["nights"] and r["cv_ratio"] <= 0.6
    checks = dict(conditional=cond)
    for name in ["half", "minus_day", "plus_day"]:
        if name == "minus_day" and 24 / r["P_h"] <= 1:
            continue
        if np.isfinite(r.get(name + "_bic", np.nan)):
            r[name + "_delta"] = r[name + "_bic"] - r["base_bic"]
            checks[name] = r[name + "_delta"] > 10
    if np.isfinite(r.get("loo_family", np.nan)):
        r["family_fraction"] = r["loo_family"] / r["nights"]
        r["same_fraction"] = r["loo_same"] / r["nights"]
        checks["blind_family"] = r["family_fraction"] >= 0.9
    else:
        assert cheap(r)
    fail = cheap(r) + [k for k, v in checks.items() if not v]
    r["fail"] = "|".join(fail) or "pass"
    r["common"] = not fail
    if r["model"] != "A":
        absolute = r.get("blind_ratio", np.inf) < 1
        r["predictive"] = absolute and not fail
        r["exploratory"] = absolute and fail == ["conditional"]
    return r


def frozen(k, d, b, series, t):
    if k in five:
        r = trials.process(("all", k, d))
        for a in [
            "P_h",
            "alternative_h",
            "delta_bic_null",
            "delta_bic_next",
            "sigma_h",
            "aperture_fractional_difference",
            "cv_conditional_rmse_mag",
            "loo_family",
            "selected",
        ]:
            np.testing.assert_allclose(
                float(r[a]),
                float(b[a]),
                rtol=2e-6,
                atol=1e-7,
                err_msg=str((k, series, a)),
            )
    else:
        r = b.copy()
        r["number"] = k
    if not cheap(r) and not np.isfinite(r.get("loo_family", np.nan)):
        r.update(refit.run((NS(**r), d)))
    r["model"] = "A"
    r["cheap_fail"] = "|".join(cheap(r))
    f = 24 / r["P_h"]
    args = (
        t,
        d.mag_aper4.values.astype(float),
        d.err.values.astype(float),
        d.night_id.values,
    )

    def fit(x, o):
        obj = pc.fit(*args, x, o)
        return NS(
            f=x, chi=obj.chi2, k=o, beta=obj.coefficients, res=obj.residual, bic=obj.bic
        )

    q = fit(f, 2)
    r.update(chi2=q.chi, bic=q.bic, bic_null=q.bic + r["delta_bic_null"])
    if np.isfinite(r.get("double_h", np.nan)):
        h = fit(24 / r["double_h"], 4)
        r["long_err"] = error(d, t, h, "A")
        r["double_delta"] = h.bic - q.bic
    classify(r)
    assert r["common"] == b["selected"], (k, r["fail"])
    return q, r


def physical(m, F, v, mode, T, d, extra):
    q, s, fits = m.search(mode, F, v, T, extra=extra)
    f = q.f
    null = m.fit(0, mode)
    aps = [
        np.linalg.norm(m.fit(f, mode, forced=q.g, y=d[c].values).beta[1:] - q.beta[1:])
        / np.linalg.norm(q.beta[1:])
        for c in ["Mag_Aper3", "Mag_Aper5"]
    ]
    amp = np.ptp(waves(np.linspace(0, 1, 1001), 1) @ q.beta[1:])
    r = dict(
        model=mode,
        nights=d.night_id.nunique(),
        P_h=24 / f,
        double_P_h=48 / f,
        alternative_h=24 / s.f,
        delta_bic_next=s.bic - q.bic,
        delta_bic_null=null.bic - q.bic,
        chi2=q.chi,
        bic=q.bic,
        bic_null=null.bic,
        edge=q.edge,
        amplitude_mag=amp,
        rms_mag=np.mean(q.res**2) ** 0.5,
        phase_gap=phase_gap(m.t, f),
        aperture_fractional_difference=max(aps),
        G=q.g,
        G_null=null.g,
        H_W=q.beta[0],
        rival_G=s.g,
        sigma_h=error(d, m.t, q, mode),
    )
    r["cheap_fail"] = "|".join(cheap(r))
    if mode == "C":
        # Fixed-G minima on the original grid plus exact C and B finalist frequencies.
        prof = m.gridmin.copy()
        fs = m.gridf.copy()
        for x in [q.f, *extra]:
            X = np.column_stack((np.ones(len(m.t)), waves(m.t, x))) / m.e[:, None]
            Q = np.linalg.qr(X)[0]
            vals = ((m.bank - Q @ (Q.T @ m.bank)) ** 2).sum(0)
            fs = np.where(vals < prof, x, fs)
            prof = np.minimum(prof, vals)
        mask = prof <= q.chi + 1
        lo, hi = min(np.min(G[mask], initial=q.g), q.g), max(
            np.max(G[mask], initial=q.g), q.g
        )
        r.update(
            G_lo=lo,
            G_hi=hi,
            G_weak=hi - lo >= 0.5,
            G_bound=min(abs(q.g + 0.25), abs(q.g - 1)) < 1e-7,
            G_peak_switch=np.any(abs(fs[mask] - q.f) * T > 0.3),
            G_max_T=np.max(abs(fs[mask] - q.f) * T, initial=0.0),
        )
    for name, u, o in [
        ("base", f, 2),
        ("half", 2 * f, 2),
        ("minus_day", f - 1, 2),
        ("plus_day", f + 1, 2),
        ("double", f / 2, 4),
    ]:
        if u <= 0:
            continue
        p = m.refine(u, 0.15 / T, mode, o)
        r[name + "_h"] = 24 / p.f
        r[name + "_bic"] = p.bic
        if o == 4:
            r["long_err"] = error(d, m.t, p, mode)
            r["double_delta"] = p.bic - q.bic
            z = m.fit(f / 2, mode, 4)
            odd = (q.chi - z.chi) / max(
                1, z.chi / (len(d) - 9 - int(mode == "C"))
            ) - 4 * np.log(len(d))
            r.update(
                delta_bic_odd_at_2P=odd,
                double_status=(
                    "asymmetry_candidate" if odd > 10 else "half_double_ambiguous"
                ),
            )
    return q, r


def task(job):
    k, d, b, series = job
    start = time.monotonic()
    t = d.emit.values - d.emit.min()
    T = np.ptp(t)
    F = np.linspace(0.2, 24, int(np.ceil(23.8 * 8 * T)) + 1)
    m = Model(d, t)
    a = frozen(k, d, b, series, t)
    v, w = m.grid(F, True)
    B = physical(m, F, v, "B", T, d, [])
    C = physical(m, F, w, "C", T, d, [B[0].f])
    assert C[0].chi <= B[0].chi + 1e-4
    if k in five:
        for i in [1, len(F) // 2, -2]:
            np.testing.assert_allclose(m.fit(F[i], "B").chi, v[i], atol=1e-5)
            assert abs(m.fit(F[i], "C").chi - w[i]) < 0.1
        if series == "illustrated":
            np.testing.assert_allclose(a[1]["long_err"], b["long_err"], rtol=1e-5)
    results = {"B": B, "C": C}
    folds = validate(d, t, F, T, results, k in five)
    for _, r in results.values():
        classify(r)
    span = 24 * d.groupby("night_id").utc.agg(np.ptp)
    cache = {}
    for key, (q, r) in dict(A=a, **results).items():
        r.update(
            series=series,
            number=k,
            points=len(d),
            nights=len(span),
            span_d=T,
            median_run_h=span.median(),
            min_run_h=span.min(),
            max_run_h=span.max(),
            fields=d.field_id.nunique(),
            D_range=np.ptp(d.D),
            phase_min_deg=np.degrees(d.alpha.min()),
            phase_span_deg=np.degrees(np.ptp(d.alpha)),
            name=d.asteroid_name.iloc[0],
        )
        cache[key] = (q, r)
    fn = CACHE / f"{series}_{k}.pkl"
    tmp = fn.with_suffix(".tmp")
    with tmp.open("wb") as file:
        pickle.dump((cache, folds), file)
    tmp.replace(fn)
    return (
        k,
        series,
        round(time.monotonic() - start, 2),
        [round(u[1]["P_h"], 6) for u in cache.values()],
    )


def main():
    start = time.monotonic()
    CACHE.mkdir(exist_ok=True)
    if not Path("illustrated.parquet").exists():
        lock()
    b = (
        pd.read_csv("inputs/after_fits.csv.gz", float_precision="round_trip")
        .query("mode=='all'")
        .set_index("number")
    )
    assert len(b) == 846 and b.index.is_unique
    c = pd.read_csv(
        "inputs/illustrated_fits.csv", float_precision="round_trip"
    ).set_index("number")
    p = pd.read_csv("inputs/illustrated_periods.csv").set_index("number")
    np.testing.assert_allclose(
        c.loc[p.index, ["P_h", "sigma_h", "double_h", "long_err"]],
        p[["P", "sigma", "Prot_candidate", "Prot_sigma"]],
    )
    jobs = []
    for series, bench in [("illustrated", c), ("native", b)]:
        for k, d in pd.read_parquet(series + ".parquet").groupby("number"):
            jobs.append((k, d, bench.loc[k].to_dict(), series))
    with ProcessPoolExecutor(4) as pool:
        for test in (True, False):
            items = [
                x
                for x in jobs
                if (x[0] in five) == test
                and not (CACHE / f"{x[3]}_{x[0]}.pkl").exists()
            ]
            for j, fu in enumerate(
                as_completed([pool.submit(task, x) for x in items]), 1
            ):
                out = fu.result()
                if test or j % 50 == 0:
                    print(j, out, round(time.monotonic() - start, 2), flush=True)
            print(
                "finished", len(items), round(time.monotonic() - start, 2), flush=True
            )
    rows = []
    for x in jobs:
        with (CACHE / f"{x[3]}_{x[0]}.pkl").open("rb") as f:
            data, _ = pickle.load(f)
        rows.extend(u[1] for u in data.values())
    df = pd.DataFrame(rows).sort_values(["series", "number", "model"])
    df.to_csv("blind.csv", index=False)
    Path("blind.sha256").write_text(sha("blind.csv") + "  blind.csv\n")
    print(df.groupby(["series", "model"]).common.sum(), time.monotonic() - start)


if __name__ == "__main__":
    main()
