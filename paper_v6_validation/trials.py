import pandas as pd, numpy as np, sys, os, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from types import SimpleNamespace
from sample import D, five

sys.path[:0] = [str(D), str(D / "census")]
import search, refit
from period_core import design, fit


def process(job):
    tag, k, d = job
    emp = tag not in ("all", "three", "span_choice", "count_choice")
    if emp:
        import gls, json

        gls.configure(d, json.load(open("private/model.json"))["field"])
    r = search.solve((k, d))
    x = SimpleNamespace(**r)
    cv = (
        x.cv_conditional_rmse_mag / x.cv_null_rmse_mag if x.cv_null_rmse_mag else np.inf
    )
    ok = bool(
        not x.edge
        and x.phase_gap < 0.2
        and x.amplitude_mag > 3 * x.rms_mag
        and x.aperture_fractional_difference <= 0.2
        and cv <= 0.6
        and x.cv_nights / x.nights >= 0.9
        and x.delta_bic_null > 25
        and x.delta_bic_next >= 10
    )
    if ok or k in five + [1514, 1557] or tag.startswith("sim"):
        r.update(refit.run((x, d)))
        ok = bool(
            ok
            and r["family_fraction"] >= 0.9
            and r["half_bic"] - r["base_bic"] > 10
            and min(r.get("minus_day_bic", np.inf), r["plus_day_bic"]) - r["base_bic"]
            > 10
        )
    t = d.emit.values - d.emit.min()
    e = d.err.values.astype(float)
    n = d.night_id.values
    f = 24 / x.P_h
    q = search.fit(t, d.mag_aper4.values.astype(float), e, n, f)
    z = design(t, n, f, 2)[0]
    a = t * f * 2 * np.pi
    grad = sum(
        2 * np.pi * t * j * (-np.sin(j * a) * u + np.cos(j * a) * v)
        for j, (u, v) in enumerate(q.coefficients[-4:].reshape(2, 2), 1)
    )
    J = np.column_stack([z, grad])
    J = gls.white(t) @ J if emp else J / e[:, None]
    r.update(
        mode=tag,
        selected=ok,
        sigma_h=24
        / f**2
        * np.sqrt(np.linalg.inv(J.T @ J)[-1, -1] * max(1, x.chi2_red)),
        scaled_gap=len(t) * np.log1p(x.delta_bic_next / q.chi2),
    )
    return r


def jobs(mode):
    p = pd.read_parquet("private/sample.parquet")
    s = pd.read_csv("private/cohorts.csv").set_index("number")
    if mode == "empirical":
        import json

        c = json.load(open("private/model.json"))
        p["err"] = np.sqrt(
            (c["scale"] * p.magerr_aper4) ** 2 + c["floor"] ** 2 + c["exposure"] ** 2
        )
    for k, g in p.groupby("number"):
        if mode != "frozen":
            yield mode, k, g
            continue
        yield "all", k, g
        first = g.groupby("night_id").head(3)
        if len(first) >= 40:
            yield "three", k, first
        for tag in ["span_choice", "count_choice"]:
            field = s.loc[k, tag]
            if field < 0:
                continue
            h = g[g.field_id == field]
            h = h[h.groupby("night_id").eid.transform("size") >= 3]
            yield tag, k, h


def execute(jobs, file):
    start = time.time()
    with ProcessPoolExecutor(int(os.getenv("WORKERS", 5))) as pool:
        rows = []
        for i, r in enumerate(pool.map(process, jobs)):
            rows.append(r)
            if i % 100 == 0:
                print(i, round(time.time() - start, 1), flush=True)
    pd.DataFrame(rows).to_csv("private/" + file + ".csv", index=False)


if __name__ == "__main__":
    execute(jobs(sys.argv[1]), sys.argv[1])
