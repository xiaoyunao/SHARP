import sys, io, itertools
from pathlib import Path
import pandas as pd, numpy as np
from astropy.time import Time
from scipy.stats import f as fdist
from scipy.interpolate import CubicSpline

D = Path("../paper_revision_20261115/period_analysis/annual_20261218")
sys.path.insert(0, str(D.parent))
from period_core import fit, refine, design

ids = [80605, 104179, 159781, 190434, 194592, 1514, 1557]


def horizons(k, tag):
    raw = Path(f"private/{k}_{tag}.txt").read_text().split("$$SOE")[1].split("$$EOE")[0]
    d = pd.read_csv(io.StringIO(raw), header=None, skipinitialspace=True)
    d["time"] = pd.to_datetime(d[0], format="%Y-%b-%d %H:%M:%S")
    return d


def odd(t, y, e, n, f):
    X = design(t, n, f / 2, 4, "night")[0] / e[:, None]
    N = X.shape[1]
    Z = X[:, list(range(N - 8)) + [N - 6, N - 5, N - 2, N - 1]]

    def project(x):
        return x @ np.linalg.pinv(x)

    H = project(Z)
    G = project(X)
    a = y / e
    b = H @ a
    u = a - b
    df = len(a) - N
    stat = np.linalg.norm((G - H) @ a) ** 2 / 4 / (np.linalg.norm(a - G @ a) ** 2 / df)
    levels, ix = np.unique(n, return_inverse=True)
    signs = (
        np.array(list(itertools.product([-1, 1], repeat=len(levels) - 1)))
        if len(levels) <= 14
        else np.random.default_rng(42).choice([-1, 1], (8192, len(levels) - 1))
    )
    w = b + u * np.c_[np.ones(len(signs)), signs][:, ix]
    val = (
        np.sum((w @ (G - H)) ** 2, axis=1) / 4 / (np.sum((w - w @ G) ** 2, axis=1) / df)
    )
    return fdist.sf(stat, 4, df), (val >= stat - 1e-8).mean()


def window(k):
    h = horizons(k, "new")
    good = (h[6] >= (25 if k == 1557 else 30)) & h[1].fillna("").str.strip().isin(
        ["", "A"]
    )
    blocks = h[good].groupby((~good).cumsum()).time.agg(["min", "max", "size"])
    row = blocks.loc[blocks["size"].idxmax()]
    return row["min"], row["max"], (row["size"] - 1) / 2


a = pd.read_csv("private/five.csv").merge(
    pd.read_csv("private/checks.csv"), validate="1:1"
)
a = a.merge(pd.read_csv("private/field.csv"), validate="1:1")
a["psf_diff"] = a.psf_on_aper4 - a.mag_aper4
a["lt_jpl_s"] = np.nan
for k, g in a.groupby("key"):
    h = horizons(k, "old")
    a.loc[g.index, "lt_jpl_s"] = CubicSpline(Time(h.time.to_numpy()).mjd, h[9] * 60)(
        g.utc
    )
a["lt_delta_s"] = a.light_seconds - a.lt_jpl_s
a["emit_closure_s"] = (
    Time(a.utc.to_numpy(), format="mjd").tdb.mjd - a.emit
) * 86400 - a.light_seconds
a["review"] = ""
for flag, cond in {
    "psf_offset": a.psf_diff.abs() > 0.15,
    "few_psf_refs": ~(a.ref_count >= 10),
    "near": a.nearest_px < 2 * a.psf_px,
    "psf": ~a.psf_ratio.between(0.67, 1.5),
    "column": a.col_sigma > 4,
    "centroid": a.centroid_px > 0.5,
    "edge": a.edge_px < 20,
    "sky": a.sky_sigma > a.groupby("key").sky_sigma.transform("median") * 2,
    "few_comp": ~(a.n_comp >= 10),
    "zp": a.zp4.abs() > 0.04,
    "no_multinight": ~(a.n_long >= 10),
    "neighbor_unknown": a.nearest_px.isna(),
}.items():
    a.loc[cond, "review"] += flag + "|"
a.review = a.review.str.strip("|").replace("", "ok")
for j, c in zip("345", ["Mag_Aper3", "mag_aper4", "Mag_Aper5"]):
    a["corrected" + j] = (a[c] - a["zp" + j]).where(a.n_comp >= 10)
a.sort_values(["key", "utc"]).drop(
    columns=[
        "source_file",
        "obj_id",
        "pred_ra_deg",
        "pred_dec_deg",
        "pred_geocentric_distance_au",
        "x_win_px",
        "y_win_px",
    ]
).to_csv("five_point_review.csv", index=False)
b = pd.read_parquet(D / "points.parquet")
st = pd.read_csv(D / "census/stable.csv").set_index("number")
rows = []
tests = []
sensitivity = []
for k in ids:
    g = b[b.key == str(k)].sort_values("utc")
    t, y, e, n = [g[c].to_numpy() for c in ("emit", "mag_aper4", "err", "night_id")]
    t = t - min(t)
    T = np.ptp(t)
    f = 24 / st.loc[k, "P_h"]
    seeds = {"P": f, "alternative": 24 / st.loc[k, "alternative_h"]}
    if k in ids[-2:]:
        seeds["reference"] = 24 / st.loc[k, "ref_h"]
    for tag, m in [("P", 1), ("2P", 0.5), ("P/2", 2)]:
        seeds[tag] = m * f
        for label, day in [("solar", 1), ("sid", 1.002737909)]:
            for sign in [1, -1]:
                seeds[tag + ("+" if sign == 1 else "-") + label] = m * f + sign * day
    start, end, dur = window(k)
    pf, pw = odd(t, y, e, n, f)
    for night in [None, *np.unique(n)]:
        keep = n != night if night is not None else np.ones(len(t), bool)
        args = [v[keep] for v in (t, y, e, n)]
        fits = {s: refine(*args, v, 0.45 / T) for s, v in seeds.items()}
        base = fits["P"][0]
        for tag, (r, edge) in fits.items():
            delta = abs(r.frequency - base.frequency)
            score = dict(
                number=k,
                peak=tag,
                period_h=24 / r.frequency,
                f_cpd=r.frequency,
                delta_bic=r.bic - base.bic,
                edge=edge,
            )
            if night is not None:
                tests.append(dict(**score, removed=night))
            else:
                rows.append(
                    dict(
                        **score,
                        N=len(y),
                        nights=len(np.unique(n)),
                        T_days=T,
                        seed_cpd=seeds[tag],
                        chi2=r.chi2,
                        bic=r.bic,
                        delta_f_T=delta * T,
                        window_abs=abs(
                            np.exp(2j * np.pi * (seeds[tag] - f) * t).mean()
                        ),
                        odd_p_F=pf,
                        odd_p_night=pw,
                        quarter_drift_h=6 / delta if delta > 1e-6 else np.nan,
                        full_double_h=48 / f,
                        min_alt_deg=25 if k == 1557 else 30,
                        start_utc=start,
                        end_utc=end,
                        continuous_h=dur,
                    )
                )
    if k in ids[:5]:
        d = a[a.key == k].sort_values("utc")
        assert np.array_equal(d.input_row, g.input_row)
        d = d.copy()
        d["offset_check4"] = d.mag_aper4.where(d.psf_diff.abs() <= 0.15)
        for col in [
            "offset_check4",
            "Mag_Aper3",
            "mag_aper4",
            "Mag_Aper5",
            "corrected3",
            "corrected4",
            "corrected5",
            "matched4",
            "jpl4",
            "psf_on_aper4",
        ]:
            v = d.mag_aper4 if col in ("matched4", "jpl4") else d[col]
            tm = t + d.lt_delta_s.to_numpy() / 86400 if col == "jpl4" else t
            for drop in [None, *np.unique(n)]:
                keep = v.notna().to_numpy() & (
                    (n != drop) if drop is not None else True
                )
                if col == "matched4":
                    keep &= d.corrected4.notna().to_numpy()
                args = tm[keep], v.to_numpy()[keep], e[keep], n[keep]
                short = refine(*args, f, 0.45 / T)[0]
                long = refine(*args, f / 2, 0.225 / T, 4)[0]
                minus = refine(*args, f - 1, 0.45 / T)[0]
                plus = refine(*args, f + 1, 0.45 / T)[0]
                sensitivity.append(
                    dict(
                        day_minus_delta_bic=minus.bic - short.bic,
                        day_plus_delta_bic=plus.bic - short.bic,
                        number=k,
                        series=col,
                        removed=drop,
                        N=sum(keep),
                        P=24 / short.frequency,
                        long_h=24 / long.frequency,
                        scaled_bic=keep.sum() * np.log(short.chi2 / long.chi2)
                        - 4 * np.log(keep.sum()),
                        bic_short_minus_long=short.bic - long.bic,
                    )
                )
l = pd.DataFrame(tests)
l.to_csv("leave_night.csv", index=False)
pd.DataFrame(rows).merge(
    l.groupby(["number", "peak"])
    .delta_bic.agg(loo_min="min", loo_max="max", loo_beats_P=lambda s: sum(s < -0.001))
    .reset_index()
).to_csv("seven_alias_review.csv", index=False)
pd.DataFrame(sensitivity).to_csv("aperture_tests.csv", index=False)
