from model import *
from scipy.ndimage import shift
import warnings

warnings.filterwarnings("ignore")


def psf(i, a, t, j):
    # Empirical template on other bright isolated stars, anchored to diameter 18.
    c = np.load(f"private/chips/{i}.npz")
    ix = c["ix"]
    x = a["X_Win"][ix] - 1
    y = a["Y_Win"][ix] - 1
    v = np.flatnonzero(ix == j).item()
    u = x - x.round()
    w = y - y.round()
    yy, xx = np.mgrid[-18:19, -18:19]
    r = np.hypot(xx, yy)
    patches = c["patch"].astype(float)
    patches[c["bad"]] = np.nan
    sky = np.nanmedian(patches[:, (r > 12) & (r < 17)], axis=1)
    noise = 1.4826 * np.nanmedian(abs(patches[:, (r > 12) & (r < 17)] - sky[:, None]), axis=1)
    h = json.loads(str(a["meta"]))
    dist = np.hypot(x - x[v], y - y[v])
    jj = np.flatnonzero(
        (dist > 0)
        & (a["Mag_Aper4"][ix] < 16.8)
        & (a["MagErr_Aper4"][ix] < 0.04)
        & ~c["bad"][:, r < 10].any(1)
    )
    jj = jj[np.argsort(dist[jj])[:55]]
    if len(jj) < 4:
        return dict(psf_N=len(jj), psf=np.nan, psf_err=np.nan, fixed_sky=np.nan)
    z = patches - sky[:, None, None]

    def align(k):
        return shift(np.nan_to_num(z[k]), (-w[k], -u[k]), order=3)

    ref = np.stack([align(k) for k in jj])
    total = ref[:, r < 9].sum(1)
    Q = np.median(ref / total[:, None, None], axis=0)
    Q /= Q[r < 9].sum()

    def solve(k, rad, constant):
        b = shift(Q, (w[k], u[k]), order=3)
        sel = (r < rad) & np.isfinite(z[k])
        f = b[sel]
        X = np.c_[f, np.ones(len(f))] if constant else f[:, None]
        Z = z[k][sel]
        h = np.linalg.lstsq(X, Z, rcond=None)[0]
        return h[0], np.linalg.norm(np.linalg.pinv(X)[0]) * noise[k], np.std(Z - X @ h) / noise[k]

    f, err, chi = solve(v, 8, True)
    fix = solve(v, 6, False)[0]
    fs = np.array([solve(k, 8, True)[0] for k in jj])
    zz = a["Mag_Aper9"][ix[jj]] + 2.5 * np.log10(fs)
    cal = np.nanmedian(zz)
    finite = np.isfinite(a["X_Win"] + a["Y_Win"])
    sep = np.sort(np.hypot(a["X_Win"][finite] - 1 - x[v], a["Y_Win"][finite] - 1 - y[v]))[1]
    return dict(
        psf=cal - 2.5 * np.log10(f),
        psf_err=np.hypot(
            1.085736 * np.sqrt(err**2 + f / h["GAIN"]) / f, scatter(zz) / np.sqrt(len(jj))
        ),
        fixed_sky=cal - 2.5 * np.log10(fix),
        nearest=sep,
        sky=sky[v],
        psf_fit=chi,
        psf_N=len(jj),
        psf_radius=dist[jj].max(),
        psf_zp=cal - h["CCDZP"],
        psf_zp68=scatter(zz),
        psf_bad=c["bad"][v, r < 6].sum(),
        raw18=f,
    )


def target(t):
    i = int(t.eid)
    a = dict(np.load(f"private/cat/{i}.npz"))
    j = np.flatnonzero(a["objID"] == int(t.obj_id)).item()
    z = get(i)
    b = train(z)
    v = np.hypot(b.x - t.x_win_px, b.y - t.y_win_px)
    g = psf(i, a, t, j)
    row = dict(
        number=t.number,
        input_row=t.input_row,
        eid=i,
        night=t.night_id,
        field=t.field_id,
        x=t.x_win_px,
        y=t.y_win_px,
        mjd=t.utc,
        emit=t.emit,
        W=t.mag_aper4,
        sigma=t.magerr_aper4,
        ap3=a["Mag_Aper3"][j],
        ap5=a["Mag_Aper5"][j],
        ap3_err=a["MagErr_Aper3"][j],
        ap5_err=a["MagErr_Aper5"][j],
        **g,
    )
    row.update(
        ch=int(amp(t.x_win_px, t.y_win_px)) + 1,
        sky_frame=l.at[i, "sky"],
        fwhm=l.at[i, "seeing_arcsec"],
        edge=min(t.x_win_px, t.y_win_px, 9217 - t.x_win_px, 9233 - t.y_win_px),
        flag=t.Flag,
        iso=t.Flag_ISO,
        group=int(t.night_id * 10000 + t.field_id),
        raw8=a["Flux_Aper4"][j] * 10 ** (0.4 * (l.at[i, "zp"] + l.at[i, "c8"] - 22.5)),
        flux=a["Flux_Aper4"][j],
        fluxerr=a["FluxErr_Aper4"][j],
    )
    row.update(
        local=np.nan, support=0, local_growth=np.nan, local_sigma=np.nan, local_check=np.nan
    )
    if len(b) > 5:
        gr, lg, err, n = (r[0] for r in local(b, [t.x_win_px], [t.y_win_px]))
        hold = z[
            (z.fold >= 3) & (np.hypot(z.x - t.x_win_px, z.y - t.y_win_px) < 1850) & (z.e4 < 0.05)
        ]
        row.update(
            support=n,
            local=-gr - lg if n >= 8 else np.nan,
            local_growth=-gr,
            local_sigma=err,
            local_check=hold.native.median(),
            check_n=len(hold),
        )
    return row


def apply_all(p, m):
    x = p.x_win_px
    y = p.y_win_px
    p["correction"] = -predict(x, y, m, "smoothnative")
    p["supported"] = x.between(25, 9191) & y.between(25, 9207)
    p["growth_correction"] = -predict(x, y, m, "smoothgrowth")
    return p


def main():
    p = pd.read_parquet("private/epochs.parquet")
    y = p[p.number.isin(ids)]
    if "pilot" in sys.argv:
        y = y[y.eid.isin([int(f.stem) for f in Path("private/anchors").glob("*.parquet")])]
    with ProcessPoolExecutor(5) as pool:
        d = pd.DataFrame(pool.map(target, [r for _, r in y.iterrows()]))
    if "pilot" in sys.argv:
        print(d.groupby("number")[["local", "psf", "psf_err"]].count())
        sys.exit()
    assert len(d) == 456 and d.input_row.is_unique
    d.to_csv("private/obs.csv", index=False)
    print(d.groupby("number")[["local", "psf", "psf_err"]].count())


def finish():
    d = pd.read_csv("private/obs.csv")
    m = json.load(open("tables/model.json"))
    p = apply_all(pd.read_parquet("private/epochs.parquet"), m)
    p = p.merge(
        d[
            [
                "input_row",
                "ap3",
                "ap3_err",
                "ap5",
                "ap5_err",
                "psf",
                "psf_err",
                "local",
                "local_sigma",
                "fixed_sky",
            ]
        ],
        how="left",
        on="input_row",
        validate="1:1",
    )
    p.to_parquet("private/corrected.parquet")
    d = d.merge(
        p[["input_row", "supported", "correction", "growth_correction"]],
        on="input_row",
        validate="1:1",
    )
    B = basis(d.x, d.y)
    d["map_sigma"] = np.sqrt(
        np.sum((B @ np.loadtxt("tables/covariance.csv", delimiter=",")) * B, axis=1)
    )
    d["corrected"] = d.W + d.correction
    d["fnew"] = d.flux * 10 ** (-0.4 * d.correction)
    z = pd.read_csv("tables/noise.csv").iloc[0]
    d["ind_sigma"] = np.hypot(d.sigma * z.scale, z.floor)
    d["shared_sigma"] = z.field
    d["fnew_err"] = d.fnew * d.ind_sigma * np.log(10) / 2.5
    np.testing.assert_allclose(d.corrected, 22.5 - 2.5 * np.log10(d.fnew), atol=0.0001)
    assert not d.duplicated(["number", "eid"]).any()
    d.to_csv("tables/epochs.csv", index=False)
    grouped = d.groupby(["number", "night", "field"])
    grouped.agg(
        N=("W", "size"),
        start=("mjd", "min"),
        end=("mjd", "max"),
        x=("x", "median"),
        y=("y", "median"),
        correction=("correction", "median"),
        local=("local", "median"),
        psf=("psf", "median"),
        W=("W", "median"),
        support=("support", "min"),
    ).to_csv("tables/field_night.csv")
    print(d.groupby("number")[["supported", "local", "psf"]].count(), d.supported.sum())


if __name__ == "__main__":
    if "finish" not in sys.argv:
        main()
    finish()
