"""Paired Monte Carlo through the complete selector on the real tracks."""

from competition import *
from scipy.stats import binomtest
from functools import lru_cache


@lru_cache(2)
def read(k):
    return pd.read_parquet("private/corrected.parquet").query("number==@k").copy()


def prep_signal(k, case):
    g = read(k)
    d, s = input_data(k, g, "F")
    t, y, e, n = arrays(d, s)
    h = dict(
        short=families[k][0],
        long=families[k][1],
        harmonic=families[k][1] / 2 if k == 197072 else families[k][0] / 2,
        null=5,
    )[case]
    best = pc.fit(t, y, e, n, 24 / h)
    wave = best.coefficients[-4:]
    phase = np.linspace(0, 1, 1024)
    X = pc.design(phase, np.zeros(len(phase)), 1)[0][:, -4:]
    amplitude = pc.fit(t, y, e, n, 24 / families[k][int(k == 197072)]).coefficients[-4:]
    if case == "harmonic":
        wave = np.array([1.0, 0.35, 0.2, -0.1])
    wave = wave * np.ptp(X @ amplitude) / np.ptp(X @ wave) if case != "null" else wave * 0
    return t, h, wave, e, s, np.ptp(X @ wave)


def classify(k, t, h):
    a, b = families[k][:2]
    for key, p in [
        ("short", a),
        ("long", b),
        ("long_harmonic", b / 2),
        ("short_harmonic", a / 2),
        ("short_double", 2 * a),
        ("long_double", 2 * b),
    ]:
        if abs(24 / p - 24 / h) * np.ptp(t) < 0.3:
            return key
    return "other"


def process(job):
    k, case, block, rep = job
    cache = Path(f"private/sim/{k}_{case}_{block}_{rep}.csv")
    if cache.exists():
        return
    g = read(k)
    t, h, wave, e, s, amp = prep_signal(k, case)
    n = g.night_id.to_numpy()
    rng = np.random.default_rng(
        [718, k, block, ["short", "long", "harmonic", "null"].index(case)]
    )
    f = np.unique(10000 * n + g.field_id, return_inverse=True)[1]
    rows = []
    # Preserved adjacent aperture residuals relative to W8, centered by field-night.
    off = [(g[c] - g.mag_aper4).to_numpy() for c in ["Mag_Aper3", "Mag_Aper5"]]
    for r in range(rep):
        a = t * 24 / h + rng.random()
        X = pc.design(a, n, 1)[0][:, -4:]
        signal = X @ wave
        z = signal + 17 + e * rng.standard_normal(len(t)) + rng.normal(0, s, f.max() + 1)[f]
        field = -g.correction.values
        raw = z + field
        sign = rng.choice([-1, 1], len(t))
        for m in ["A", "C", "F", "no_step"]:
            v = g.copy()
            v.mag_aper4 = raw if m != "no_step" else z
            for col, noise in zip(["Mag_Aper3", "Mag_Aper5"], off):
                v[col] = v.mag_aper4 + sign * noise
            d, sig = input_data(k, v, m)
            q = measure(k, d, m, sig, False)[0]
            family = classify(k, t, q["P_h"])
            gls.configure(d, sig)
            co = pc.fit(t, d.mag_aper4.values, d.err.values, n, 24 / h).coefficients[-4:]
            real = pc.fit(t, signal, d.err.values, n, 24 / h).coefficients[-4:]
            phase = (
                np.angle((co[0] + 1j * co[1]) / (real[0] + 1j * real[1])) / (2 * np.pi)
                if amp > 0
                else np.nan
            )
            rows.append(
                dict(
                    number=k,
                    truth=case,
                    h=h,
                    amp=amp,
                    trial=block * rep + r,
                    mode=m,
                    raw=family,
                    result=family if q["selected"] else "reject",
                    selected=q["selected"],
                    failed=q["failed"],
                    P_h=q["P_h"],
                    amp_ratio=np.linalg.norm(co) / np.linalg.norm(real) if amp > 0 else np.nan,
                    phase=phase,
                )
            )
    pd.DataFrame(rows).to_csv(cache, index=False)


def report(rep, B):
    a = pd.concat(
        [
            pd.read_csv(f, keep_default_na=False, na_values=[""])
            for f in sorted(Path("private/sim").glob(f"*_{rep}.csv"))
        ]
    )
    a["truth"] = a.truth.replace("null", "zero")
    assert len(a) == B * rep * 32 and not a.duplicated(["number", "mode", "truth", "trial"]).any()
    fields = ["number", "truth", "mode"]
    out = []
    for key, b in a.groupby(fields):
        for tag in ["raw", "result"]:
            for name in [
                "short",
                "long",
                "short_harmonic",
                "long_harmonic",
                "short_double",
                "long_double",
                "other",
                "reject",
            ]:
                mask = b[tag] == name
                n = mask.sum()
                ci = binomtest(n, len(b)).proportion_ci(method="wilson")
                out.append(
                    dict(zip(fields, key))
                    | dict(
                        h=b.h.iloc[0],
                        amplitude=b.amp.iloc[0],
                        stage=tag,
                        outcome=name,
                        N=len(b),
                        count=n,
                        fraction=n / len(b),
                        first_half=mask[b.trial < B * rep / 2].mean(),
                        lo=ci.low,
                        hi=ci.high,
                    )
                )
    pd.DataFrame(out).to_csv("tables/confusion.csv", index=False)
    a["phase_abs"] = a.phase.abs()
    a.groupby(fields).agg(
        pass_rate=("selected", "mean"),
        median_amp_ratio=("amp_ratio", "median"),
        p16=("amp_ratio", lambda v: v.quantile(0.16)),
        p84=("amp_ratio", lambda v: v.quantile(0.84)),
        phase50=("phase_abs", "median"),
        phase90=("phase_abs", lambda v: v.quantile(0.9)),
    ).to_csv("tables/signals.csv")
    print(pd.crosstab([a.number, a.truth, a["mode"]], a.raw).to_string())


if __name__ == "__main__":
    Path("private/sim").mkdir(exist_ok=True)
    B, rep = (30, 10) if len(sys.argv) == 1 else (2, 1)
    jobs = list(
        itertools.product(candidates, ["short", "long", "harmonic", "null"], range(B), [rep])
    )
    with ProcessPoolExecutor(int(os.getenv("SLURM_CPUS_PER_TASK", 5))) as pool:
        for j, _ in enumerate(pool.map(process, jobs)):
            if j % 10 == 0:
                print("block", j, flush=True)
    report(rep, B)
