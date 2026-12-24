"""Period-family contrasts at fixed times and nuisance projections."""

from period import *
from astropy.coordinates import get_sun
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
candidates = [92554, 197072]


def arrays(d, s):
    gls.configure(d, s)
    return (
        d.emit.values - d.emit.min(),
        d.mag_aper4.to_numpy(float),
        d.err.to_numpy(float),
        d.night_id.values,
    )


def project(t, n):
    L = gls.white(t)
    B = L @ pc.design(t, n, 2)[0][:, :-4]
    return L - B @ np.linalg.pinv(B) @ L


def signal(t, f):
    return np.exp(2j * np.pi * np.outer(t, f))


def window(k, mode, t, n):
    fs, fl = 24 / np.array(families[k][:2])
    P = project(t, n)
    dt = np.diff(np.sort(t))
    ft = 1 / np.median(dt[dt < 0.14])
    sid = 1.002737909
    u = fs - fl
    tags = dict(
        difference=u,
        solar=round(u),
        sidereal=round(u / sid) * sid,
        cadence=ft,
        twice_long=fs - 2 * fl,
        day=1,
        sidereal_day=sid,
    )
    w = np.unique(np.r_[np.linspace(0, 25, 5001), list(tags.values())])
    c = signal(t, w)
    z = P @ signal(t, fl)
    v = P @ signal(t, fl + w)
    out = pd.DataFrame(
        dict(
            number=k,
            mode=mode,
            offset=w,
            raw=abs(c.mean(0)),
            projected=abs(z.conj().T @ v).ravel() / np.linalg.norm(z) / np.linalg.norm(v, axis=0),
        )
    )
    out["tag"] = out.offset.map({v: k for k, v in tags.items()})
    return out


def scan(args, f):
    y, null = search.profile(*args, f)
    return null - y


def wide(k, m, args):
    t = args[0]
    T = np.ptp(t)
    grid = np.linspace(0.1, 48, int(np.ceil(47.9 * 8 * T)) + 1)
    z = scan(args, grid)
    peaks = find_peaks(-z)[0]
    fits = [pc.refine(*args, grid[j], 0.14 / T)[0] for j in peaks[np.argsort(z[peaks])[:8]]]
    fits = sorted([u for u in fits if u], key=lambda u: u.bic)
    return [
        dict(number=k, mode=m, rank=j + 1, h=24 / u.frequency, delta=u.bic - fits[0].bic)
        for j, u in enumerate(fits)
    ]


def subset(k, m, args, d):
    t, y, e, n = args
    mixed = d.groupby("physical").field_id.transform("nunique").values > 1
    cases = [
        ("all", 0, np.ones(len(d), bool)),
        ("single_only", 0, ~mixed),
        ("mixed_only", 0, mixed),
    ]
    for col in ["physical", "field_id"]:
        for h in d[col].unique():
            cases.append((col, h, d[col].values == h))
    result = []
    for cat, label, ok in cases:
        a = tuple(u[ok] for u in args)
        r = dict(
            number=k,
            mode=m,
            group=cat,
            label=label,
            N=sum(ok),
            span_h=np.ptp(a[0]) * 24 if ok.any() else 0,
            df=sum(ok) - len(set(a[-1])) - 4,
        )
        result.append(r)
        if not ok.any():
            continue
        P = project(a[0], a[-1])
        chi = []
        for name, h in zip(["short", "long"], families[k][:2]):
            X = P @ pc.design(a[0], a[-1], 24 / h)[0][:, -4:]
            v = P @ a[1]
            c, _, rank, _ = np.linalg.lstsq(X, v, rcond=1e-8)
            r[name + "_rank"] = rank
            chi.append(np.linalg.norm(v - X @ c) ** 2 if rank == 4 and r["df"] > 0 else np.nan)
        r["fixed_gap"] = chi[0] - chi[1]
        if r["df"] > 0 and r["span_h"] > 12:
            grid = np.linspace(0.2, 24, 1 + int(np.ceil(23.8 * 8 * np.ptp(a[0]))))
            power = scan(a, grid)
            r["grid_h"] = 24 / grid[power.argmin()]
            r["gap"] = gap(*a, k, np.ptp(t))
    return result


def reduced(k, d, mode, s):
    a = pd.read_parquet(
        "annual/inputs/known_matched.parquet", columns=["pred_ra_deg", "pred_dec_deg"]
    ).iloc[d.input_row]
    # fixed geocentric triangle, date-dependent Sun in ICRS axes
    sun = get_sun(Time(d.utc.values, format="mjd"))
    al, dec = np.deg2rad(a.values.T)
    D = d.light_seconds.values / 499.004783836
    c = np.sin(dec) * np.sin(sun.dec.rad) + np.cos(dec) * np.cos(sun.dec.rad) * np.cos(
        al - sun.ra.rad
    )
    R = sun.distance.au
    r = np.sqrt(D**2 + R**2 - 2 * D * R * c)
    phase = np.arccos((r * r + D * D - R * R) / (2 * r * D))
    rows = []
    for g in [0, 0.15, 0.4]:
        x = d.copy()
        tan = np.tan(phase / 2)
        model = 5 * np.log10(r * D) - 2.5 * np.log10(
            (1 - g) * np.exp(-3.33 * tan**0.63) + g * np.exp(-1.87 * tan**1.22)
        )
        x.mag_aper4 = x.mag_aper4 - model
        orig = x.night_id.copy()
        # Preserve physical field covariance despite a shared constant
        args = arrays(x, s)
        args = (*args[:-1], np.zeros(len(d)))
        grid = np.linspace(0.2, 24, 1 + int(np.ceil(23.8 * 8 * np.ptp(args[0]))))
        p = scan(args, grid)
        f = grid[p.argmin()]
        rows.append(
            dict(
                number=k,
                mode=mode,
                G=g,
                phase_min=min(np.rad2deg(phase)),
                phase_max=max(np.rad2deg(phase)),
                r_min=min(r),
                r_max=max(r),
                D_min=min(D),
                D_max=max(D),
                range_mag=np.ptp(model),
                grid_h=24 / f,
                gap=gap(*args, k, np.ptp(args[0])),
                chi_red=p.min() / (len(x) - 6),
            )
        )
    return rows


def main():
    p = pd.read_parquet("private/corrected.parquet")
    profiles = []
    windows = []
    folds = []
    sub = []
    ws = []
    scaled = []
    hg = []
    for k in ids:
        g = p[p.number == k]
        for m in ["A", "B", "C", "D1", "D2", "E", "F", "ap3", "ap5", "psf", "fixed", "local"]:
            d, s = input_data(k, g, m)
            if d.mag_aper4.isna().any():
                continue
            args = arrays(d, s)
            t, y, e, n = args
            full = search.solve((k, d)) if not m.startswith("D") else None
            if k in candidates or k in [104179, 159781]:
                sub.extend(subset(k, m, args, d))
            if k in candidates and m in ["A", "B", "C", "D1", "D2", "E", "F"]:
                windows.append(window(k, m, t, n))
                ws.extend(wide(k, m, args))
                for h in families[k][:2]:
                    f = 24 / h + np.linspace(-2.25, 2.25, 1801) / np.ptp(t)
                    z = scan(args, f)
                    direct = pc.fit(*args, 24 / h)
                    np.testing.assert_allclose(direct.chi2, z[len(f) // 2], rtol=1e-6)
                    profiles.append(pd.DataFrame(dict(number=k, mode=m, seed=h, f=f, chi=z)))
            if m in ["A", "F"]:
                for tag, h in [
                    ("best", full["P_h"]),
                    ("short", families[k][0]),
                    ("long", families[k][1]),
                ]:
                    b = pc.refine(*args, 24 / h, 0.45 / np.ptp(t))[0]
                    X = pc.design(t, n, b.frequency)[0]
                    offset = X[:, :-4] @ b.coefficients[:-4]
                    folds.append(
                        pd.DataFrame(
                            dict(
                                number=k,
                                mode=m,
                                peak=tag,
                                eid=d.eid,
                                h=24 / b.frequency,
                                phase=t * b.frequency % 1,
                                y=y - offset,
                                error=e,
                                curve=y - offset - b.residual,
                                residual=b.residual,
                            )
                        )
                    )
            if k in candidates and m in ["A", "B", "F"]:
                hg.extend(reduced(k, d, m, s))
                for fac in [0.8, 0.9, 1, 1.1, 1.2, 1.3]:
                    u = d.copy()
                    u.err = u.err * fac
                    v = measure(k, u, m, s * fac, False)[0]
                    scaled.append(
                        {
                            j: v.get(j)
                            for j in [
                                "number",
                                "mode",
                                "P_h",
                                "delta_bic_next",
                                "delta_bic_null",
                                "scaled_gap",
                                "loo_family",
                                "selected",
                                "failed",
                            ]
                        }
                        | dict(factor=fac)
                    )
    for name, data in [("profiles", profiles), ("window", windows), ("lightcurves", folds)]:
        pd.concat(data).to_csv("tables/" + name + ".csv.gz", index=False, float_format="%.10g")
    for name, data in [("subsets", sub), ("wide", ws), ("scaled", scaled), ("HG", hg)]:
        pd.DataFrame(data).to_csv("tables/" + name + ".csv", index=False)


if __name__ == "__main__":
    main()
