"""Run the pinned selector in process-isolated covariance configurations."""

from prep import *
import os, sys, inspect, itertools
from concurrent.futures import ProcessPoolExecutor
from scipy.signal import find_peaks
import sample

sample.D = Path("annual/period_analysis/annual_20261218").resolve()
import trials, search, refit, gls, period_core as pc

old = pd.read_csv("base/errors.csv").iloc[0]
families = {
    92554: [3.525453, 7.049156],
    197072: [1.04906, 8.49576, 4.248127, 1.072557],
    104179: [3.04715, 6.98368],
    159781: [4.74818, 5.92151],
    80605: [2.50726, 5.01476],
    190434: [2.55248, 2.85735],
    194592: [2.85096, 5.70236],
}


def input_data(k, g, mode):
    d = g.copy()
    d["physical"] = d.night_id
    s = 0.0
    if mode in ["B", "C", "D2"]:
        d.err = np.sqrt((d.magerr_aper4 * old.scale) ** 2 + old.floor**2 + old.exposure**2)
    if mode == "C":
        s = old.field
    if mode.startswith("D"):
        d.night_id = d.night_id * 10000 + d.field_id
    if mode in ["E", "F", "local"]:
        corr = d.local if mode == "local" else d.correction
        for c in ["mag_aper4", "Mag_Aper3", "Mag_Aper5"]:
            d[c] = d[c] + corr
        if mode == "F":
            model = pd.read_csv("tables/noise.csv").iloc[0]
            d.err = np.sqrt((d.magerr_aper4 * model.scale) ** 2 + model.floor**2)
            s = model.field
    if mode == "fixed":
        d.mag_aper4 = d.fixed_sky
        d.err = np.hypot(d.psf_err, 0.03)
    if mode in ["ap3", "ap5", "psf"]:
        d.mag_aper4 = d[mode]
        d.err = np.hypot(d[mode + "_err"], 0.03)
    return d, s


def cv(t, y, e, n, f, width):
    squared = []
    null = []
    for label in np.unique(n // 10000):
        test = n // 10000 == label
        train = ~test
        if test.sum() < 3 or pc.phase_gap(t[train], f) > 0.5:
            continue
        q, edge = pc.refine(t[train], y[train], e[train], n[train], f, width)
        if q is None or edge:
            continue
        x, _ = pc.design(t[test], n[test], q.frequency)

        def res(v):
            L = gls.white(t[test])
            B = L @ x[:, :-4]
            return np.linalg.norm(L @ v - B @ np.linalg.lstsq(B, L @ v, rcond=None)[0]) ** 2

        squared.append(res(y[test] - x[:, -4:] @ q.coefficients[-4:]))
        null.append(res(y[test]))
    return dict(
        cv_nights=len(squared),
        cv_conditional_rmse_mag=np.sqrt(sum(squared) / len(t)),
        cv_null_rmse_mag=np.sqrt(sum(null) / len(t)),
    )


def odd(t, y, n, f):
    L = gls.white(t)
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


def evaluate(job):
    k, g, mode, detail = job
    d, s = input_data(k, g, mode)
    return measure(k, d, mode, s, detail)


def measure(k, d, mode, s, detail):
    gls.configure(d, s)
    if not hasattr(search, "native_cv"):
        search.native_cv = search.held_night_test
    search.held_night_test = cv if mode.startswith("D") else search.native_cv
    t = d.emit.values - d.emit.min()
    n = d.night_id.values
    y = d.mag_aper4.to_numpy(float)
    e = d.err.to_numpy(float)
    T = np.ptp(t)
    p = d.physical.values
    r = search.solve((k, d))
    f = 24 / r["P_h"]
    N = len(t)
    J = len(np.unique(p))
    q = pc.fit(t, y, e, n, f)
    z = pc.design(t, n, f)[0]
    a = t * f * 2 * np.pi
    grad = sum(
        2 * np.pi * t * j * (-np.sin(j * a) * u + np.cos(j * a) * v)
        for j, (u, v) in enumerate(q.coefficients[-4:].reshape(2, 2), 1)
    )
    H = gls.white(t) @ np.column_stack([z, grad])
    r.update(
        mode=mode,
        nights=J,
        groups=len(np.unique(n)),
        singletons=sum(pd.Series(n).value_counts() == 1),
        rank=np.linalg.matrix_rank(H),
        condition=np.linalg.cond(H),
        freq=f,
        sigma_h=24 / f**2 * np.sqrt(np.linalg.inv(H.T @ H)[-1, -1] * max(1, r["chi2_red"])),
        scaled_gap=N * np.log1p(r["delta_bic_next"] / q.chi2),
    )
    gates = dict(
        edge=not r["edge"],
        phase=r["phase_gap"] < 0.2,
        amplitude=r["amplitude_mag"] > 3 * r["rms_mag"],
        aperture=r["aperture_fractional_difference"] <= 0.2,
        cv=(r["cv_conditional_rmse_mag"] or np.inf) <= (r["cv_null_rmse_mag"] or 0) * 0.6,
        coverage=r["cv_nights"] >= 0.9 * J,
        null=r["delta_bic_null"] > 25,
        second=r["delta_bic_next"] >= 10,
    )
    omissions = []
    family = []
    if detail or all(gates.values()):
        grid = np.linspace(0.2, 24, int(np.ceil(23.8 * 8 * T)) + 1)
        for night in np.unique(p):
            tr = p != night
            args = t[tr], y[tr], e[tr], n[tr]
            power, null = search.profile(*args, grid)
            idx = find_peaks(power)[0]
            seeds = grid[idx[np.argsort(-power[idx])[:4]]]
            fits = [pc.refine(*args, h, min(0.14 / T, h - 0.2, 24 - h))[0] for h in seeds]
            best = min((v for v in fits if v), key=lambda v: v.chi2)
            h = best.frequency
            row = dict(
                number=k,
                mode=mode,
                night=night,
                h=24 / h,
                same=abs(h - f) * T < 0.25,
                family=min(abs(h - v) for v in [f, 2 * f, f / 2]) * T < 0.25,
                daily=abs(abs(h - f) - 1) * T < 0.25,
            )
            if detail:
                for v in seeds[:1]:
                    np.testing.assert_allclose(
                        null - power[np.argmin(abs(grid - v))], pc.fit(*args, v).chi2, rtol=1e-5
                    )
                row["short_minus_long"] = gap(*args, k, T)
                row["odd_gap"] = search.half_cycle_test(*args, f / 2)["half_cycle_delta_bic"]
            omissions.append(row)
        for tag in ["same", "family", "daily"]:
            r["loo_" + tag] = sum(x[tag] for x in omissions)
        gates["loo"] = r["loo_family"] >= 0.9 * J
        base_bic = pc.refine(t, y, e, n, f, 0.15 / T)[0].bic
        for tag, h, order in [
            ("half", 2 * f, 2),
            ("double", f / 2, 4),
            ("minus", f - 1, 2),
            ("plus", f + 1, 2),
        ]:
            if h <= 0:
                continue
            b = pc.refine(t, y, e, n, h, 0.15 / T, order)[0]
            if b:
                r[tag + "_gap"] = b.bic - base_bic
                r[tag + "_h"] = 24 / b.frequency
        gates["half"] = r.get("half_gap", 0) > 10
        gates["day"] = min(r.get("minus_gap", np.inf), r.get("plus_gap", np.inf)) > 10
    if detail:
        r["odd_p"] = odd(t, y, n, f)
        for j, h in enumerate(families[k]):
            b = pc.refine(t, y, e, n, 24 / h, 0.45 / T)[0]
            family.append(
                dict(
                    number=k,
                    mode=mode,
                    seed_h=h,
                    period=24 / b.frequency,
                    delta=b.bic - q.bic,
                    scaled=N * np.log(b.chi2 / q.chi2),
                )
            )
        r["short_minus_long"] = gap(t, y, e, n, k, T)
        for j, c in enumerate(q.coefficients[-4:]):
            r["harm" + str(j)] = c
    r["failed"] = " ".join(k for k, v in gates.items() if not v)
    r["selected"] = all(gates.values())
    return r, omissions, family


def gap(t, y, e, n, k, T):
    b = [pc.refine(t, y, e, n, 24 / h, 0.45 / T)[0] for h in families[k][:2]]
    return b[0].bic - b[1].bic if all(b) else np.nan


def run(jobs, tag):
    with ProcessPoolExecutor(int(os.environ.get("SLURM_CPUS_PER_TASK", 4))) as pool:
        a, b, c = zip(*pool.map(evaluate, jobs))
    pd.DataFrame(a).to_csv("tables/" + tag + ".csv", index=False)
    if any(c):
        for vals, name in [(b, "omit"), (c, "peaks")]:
            pd.DataFrame(sum(vals, [])).to_csv(f"tables/{tag}_{name}.csv", index=False)


if __name__ == "__main__":
    df = pd.read_parquet("private/epochs.parquet")
    run(
        [
            (k, g, m, True)
            for k, g in df[df.number.isin(ids)].groupby("number")
            for m in ["A", "B", "C", "D1", "D2"]
        ],
        "native",
    )
