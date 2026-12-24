"""Blank apertures on calibrated native frames. Never modify L1/L2."""

from catalogs import *
from scipy.stats import binned_statistic
import gzip, json


def width(f):
    a, b = np.percentile(f, [16, 84])
    return (b - a) / 2


def work(task):
    i, r = task
    dest = Path("blank") / f"{i}.json"
    if dest.exists():
        return
    out = {"eid": i}
    try:
        folder = base(r["night"])
        name = cat(r)
        with fits.open(folder / "L2" / name, memmap=False) as h:
            a = h[1].data
            hdr = h[1].header
            zp = float(hdr["CCDZP"])
            corr = float(hdr["APER08"])
            gain = float(hdr["GAIN"])
            assert hdr["APER_REF"] == 18 and gain > 0
            m = a["Mag_Aper4"]
            f = a["Flux_Aper4"]
            e = a["FluxErr_Aper4"]
            good = (m > 13) & (m < 19) & (f > 0) & (a["Flag"] == 0)
            closure = np.median((m + 2.5 * np.log10(f))[good]) - 22.5
            err_ratio = np.median(
                a["MagErr_Aper4"][good] * f[good] / e[good] * np.log(10) / 2.5
            )
            pos = np.c_[a["X_Win"] - 1, a["Y_Win"] - 1]
            finite = np.isfinite(pos).all(axis=1)
            allsrc = cKDTree(pos[finite])
            bright = finite & (m < 15)
            halo = cKDTree(pos[bright])
            stars = np.flatnonzero(finite & good & (m < 16) & (a["Class_ANN"] > 0.9))
            stars = stars[allsrc.query(pos[stars], k=2)[0][:, 1] > 25][:300]
            out.update(
                zp=zp,
                c8=corr,
                gain=gain,
                sky=float(hdr["SKY"]),
                seeing=float(hdr["FWHM"]),
                flux_closure=closure,
                error_ratio=err_ratio,
            )
        rng = np.random.default_rng(244001 + i)
        with gzip.open(folder / "L1" / name.replace("_cat", "")) as fp:
            assert fits.Header.fromfile(fp)["NAXIS"] == 0

            def plane():
                head = fits.Header.fromfile(fp)
                dt = {-32: ">f4", 16: ">i2", 8: "u1", 32: ">i4"}[head["BITPIX"]]
                sz = head["NAXIS1"] * head["NAXIS2"] * np.dtype(dt).itemsize
                a = np.frombuffer(fp.read(sz), dt).reshape(
                    head["NAXIS2"], head["NAXIS1"]
                )
                fp.read((-sz) % 2880)
                assert head.get("BSCALE", 1) == 1
                return a, head

            im, hi = plane()
            fl, hf = plane()
            assert (
                im.shape == fl.shape == (9232, 9216)
                and hi["EXTNAME"] == "IMG"
                and hf["EXTNAME"] == "FLG"
                and not hi.get("BZERO", 0)
            )
        # Non-overlapping core positions per amplifier. Local sky uses a clipped annulus.
        col = np.repeat(np.arange(16), 550)
        x = (col % 8) * 1152 + rng.integers(36, 1116, len(col))
        y = (col // 8) * 4616 + rng.integers(36, 4580, len(col))
        xy = np.c_[x, y]
        sep = allsrc.query(xy)[0]
        bh = halo.query(xy)[0]
        idx = np.unique(np.c_[x // 24, y // 24], axis=0, return_index=True)[1]
        ix = idx[(sep[idx] > 8) & (bh[idx] > 50)]
        ix = ix[cKDTree(xy[ix]).query(xy[ix], k=2)[0][:, 1] > 12]

        def phot(X, Y):
            yy, xx = np.mgrid[-30:31, -30:31]
            rr = np.hypot(xx, yy)
            ann = (rr >= 10) & (rr < 30) & ((xx + 2 * yy) % 4 == 0)
            core = rr < 5
            sky = im[Y[:, None] + yy[ann], X[:, None] + xx[ann]].astype(float)
            flag = fl[Y[:, None] + yy[ann], X[:, None] + xx[ann]] != -hf.get("BZERO", 0)
            sky[flag] = np.nan
            med = np.nanmedian(sky, axis=1)
            sig = 1.4826 * np.nanmedian(abs(sky - med[:, None]), axis=1)
            sky[abs(sky - med[:, None]) > 3 * sig[:, None]] = np.nan
            bg = np.nanmean(sky, axis=1)
            valid = (np.isfinite(sky).sum(axis=1) > 0.75 * ann.sum()) & (
                ~(
                    fl[Y[:, None] + yy[core], X[:, None] + xx[core]]
                    != -hf.get("BZERO", 0)
                ).any(axis=1)
            )
            wt = (
                sum(
                    ((xx[core] + i) ** 2 + (yy[core] + j) ** 2 < 16).astype(float)
                    for i in np.arange(-2, 3) / 5
                    for j in np.arange(-2, 3) / 5
                )
                / 25
            )
            flux = im[Y[:, None] + yy[core], X[:, None] + xx[core]].astype(float) @ wt
            return flux - bg * wt.sum(), valid, flux - med * wt.sum(), wt

        vals = []
        for part in np.array_split(ix, 1 + len(ix) // 400):
            if len(part):
                v, ok, b, w = phot(x[part], y[part])
                vals.append(np.c_[v[ok], b[ok], part[ok]])
        v, b, j = np.vstack(vals).T
        j = j.astype(int)
        assert len(j) > 100
        sb = width(v)
        q = np.percentile(v, [16, 50, 84])
        # Effective source shot coefficient for a Gaussian approximation to the PSF.
        yy, xx = np.mgrid[-30:31, -30:31]
        rr = np.hypot(xx, yy)
        ps = np.exp(-0.5 * (rr[rr < 5] / (out["seeing"] / 2.355)) ** 2)
        factor = (ps @ w**2) / (ps @ w)

        def f5(s):
            z = 25 * factor / gain
            return 0.5 * (z + np.sqrt(z * z + 100 * s * s))

        def mag(f):
            return zp + corr - 2.5 * np.log10(f)

        local = []
        nums = []
        for k in range(16):
            vs = v[col[j] == k]
            nums.append(len(vs))
            local.append(mag(f5(width(vs))) if len(vs) >= 30 else np.nan)
        medlim = np.median(
            np.repeat(
                np.array(local)[np.isfinite(local)], np.array(nums)[np.isfinite(local)]
            )
        )
        # Forced source of fixed known aperture flux at each blank, no detection cut.
        target = f5(sb)
        injected = (
            v
            + (rng.poisson(target * gain * ps / (ps @ w), (len(v), len(ps))) @ w) / gain
        )
        out.update(
            n=len(j),
            channels=sum(np.isfinite(local)),
            width=sb,
            median=q[1],
            negative=q[1] - q[0],
            positive=q[2] - q[1],
            half=width(v[: len(v) // 2]),
            sky_med=width(b),
            mask12=width(v[sep[j] > 12]) if sum(sep[j] > 12) > 100 else np.nan,
            mask16=width(v[sep[j] > 16]) if sum(sep[j] > 16) > 100 else np.nan,
            shot=factor,
            f5=target,
            limit=medlim,
            pooled=mag(target),
            no_shot=mag(5 * sb),
            channel_iqr=np.subtract(*np.nanpercentile(local, [75, 25])),
            sn_inj=target / width(injected),
            bias_inj=np.median(injected) / target - 1,
        )
        for k, l in enumerate(local):
            out[f"ch{k+1}"] = l
        if len(stars):
            X, Y = np.rint(pos[stars]).astype(int).T
            inside = (X > 31) & (X < 9184) & (Y > 31) & (Y < 9200)
            X, Y, stars = X[inside], Y[inside], stars[inside]
            if len(X):
                flux, ok, _, _ = phot(X, Y)
                ok &= flux > 0
                out["signed_check"] = np.median(mag(flux[ok]) - m[stars[ok]])
                out["growth18_30"] = np.median(
                    a["Mag_Aper15"][stars] - a["Mag_Aper9"][stars]
                ) - float(hdr.get("APER30", np.nan))
        out["status"] = "ok"
    except Exception as e:
        out["status"] = type(e).__name__ + " " + str(e)[:80]
    dest.write_text(json.dumps(out, default=float))
    print(i, out["status"], out.get("n"), out.get("limit"), flush=True)


if __name__ == "__main__":
    Path("blank").mkdir(exist_ok=True)
    a = list(enumerate(csv.DictReader(open("ledger.csv"))))
    from collections import defaultdict

    g = defaultdict(list)
    rng = np.random.default_rng(6044)
    for t in a:
        g[t[1]["noon_night"]].append(t)
    for group in g.values():
        rng.shuffle(group)
    nights = list(g)
    rng.shuffle(nights)
    tasks = [
        g[n][j]
        for j in range(max(map(len, g.values())))
        for n in nights
        if j < len(g[n])
    ]
    with ProcessPoolExecutor(int(sys.argv[1])) as pool:
        list(pool.map(work, tasks[: int(sys.argv[2])]))
