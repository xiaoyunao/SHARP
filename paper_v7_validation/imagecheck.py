"""Forced recovery on private copies, all coordinates are zero-based locally."""

from collect import *
from scipy.ndimage import shift
import subprocess, tempfile, time
from pathlib import Path
import sep

Path("private/image").mkdir(exist_ok=True)
delta = np.array([-1.0, -0.5, -0.25, 0, 0.25, 0.5, 1.0, 9.0])
conv = "/pipeline/backup/smtpipeline_20261130/photometry/default.conv"


def width(v):
    return np.diff(np.nanpercentile(v, [16, 84]))[0] / 2 if len(v) >= 6 else np.nan


def weights(dx, dy, r=4, size=5):
    yy, xx = np.mgrid[-size : size + 1, -size : size + 1]
    return (
        sum(
            ((xx + u - dx[:, None, None]) ** 2 + (yy + v - dy[:, None, None]) ** 2 < r * r)
            for u in np.arange(-2, 3) / 5
            for v in np.arange(-2, 3) / 5
        )
        / 25
    )


def forced(im, mask, x, y, z, old=False):
    # Local sky on pixels outside the independently mapped sources
    u, v = np.rint([x, y]).astype(int)
    yy, xx = np.mgrid[-30:31, -30:31]
    r = np.hypot(xx, yy)
    ann = (r >= 10) & (r < 30) & ((xx + 2 * yy) % 4 == 0)
    ind = v[:, None] + yy[ann], u[:, None] + xx[ann]
    sky = im[ind].astype(float)
    sky[mask[ind]] = np.nan

    def clipped(a):
        med = np.nanmedian(a, axis=1)
        sig = 1.4826 * np.nanmedian(abs(a - med[:, None]), axis=1)
        a[abs(a - med[:, None]) > 3 * sig[:, None]] = np.nan
        return np.nanmean(a, axis=1), med

    initial, med = clipped(sky.copy())
    sky[z[ind]] = np.nan
    clean, mid = clipped(sky)
    # Robust local median (fixed before recovery)
    I = v[:, None, None] + yy[25:36, 25:36], u[:, None, None] + xx[25:36, 25:36]
    wt = weights(x - u, y - v)
    f = (im[I] * wt).sum((1, 2))
    area = wt.sum((1, 2))
    good = (~(mask[I] & (wt > 0)).any((1, 2))) & (np.isfinite(sky).sum(1) > 90)
    return np.c_[
        f - initial * area, f - med * area, f - clean * area, f - mid * area, good, area, f
    ]


def empirical(im, mask, xx, yy, a):
    samples = []
    for k, (pic, bad, x, y) in enumerate(zip(im, mask, xx, yy)):
        X = a["X_Win"] - 1 - x
        Y = a["Y_Win"] - 1 - y
        ok = (
            (X > 19)
            & (X < 492)
            & (Y > 19)
            & (Y < 492)
            & (a["Class_ANN"] > 0.7)
            & (a["Mag_Aper4"] > 12.8)
            & (a["Mag_Aper4"] < 17)
            & (a["MagErr_Aper4"] < 0.04)
            & (a["Flag"] == 0)
            & (a["Flag_ISO"] == 0)
        )
        for j in np.flatnonzero(ok)[:50]:
            u, v = np.rint([X[j], Y[j]]).astype(int)
            sl = np.s_[v - 18 : v + 19, u - 18 : u + 19]
            if bad[sl].any():
                continue
            b = shift(pic[sl], (v - Y[j], u - X[j]), order=3)
            axis = np.arange(-18, 19)
            r = np.hypot(axis[:, None], axis)
            b -= np.median(b[(r > 13) & (r < 17)])
            tot = b[r <= 9].sum()
            if tot > 0:
                samples.append((k, b / tot))
    if len(samples) < 6:
        return {}
    result = {}
    axis = np.arange(-18, 19)
    r = np.hypot(axis[:, None], axis)
    for k in range(16):
        order = sorted(
            range(len(samples)),
            key=lambda j: abs(samples[j][0] % 8 - k % 8) + 4 * abs(samples[j][0] // 8 - k // 8),
        )
        train = [samples[j][1] for j in order if j % 4][:32]
        test = [samples[j][1] for j in order if not j % 4][:12]
        if len(train) < 4:
            continue
        ps = np.median(train, axis=0)
        ps[r > 10] = 0
        ps = np.maximum(ps, 0)
        ps /= ps[r <= 9].sum()
        hold = np.median([b[r <= 4].sum() for b in test])
        result[k] = (ps, len(train), len(test), hold)
    return result


def blind(pic, bad, gain, x, y):
    with tempfile.TemporaryDirectory(dir="private") as tmp:
        path = Path(tmp)
        (path / "p").write_text("X_IMAGE\nY_IMAGE\nFLUX_APER\nFLUXERR_APER\n")
        fits.writeto(path / "in.fits", pic)
        fits.writeto(path / "w.fits", np.where(bad, 0, 1).astype("f4"))
        cmd = f"source-extractor in.fits -PARAMETERS_NAME p -CATALOG_NAME c -CATALOG_TYPE ASCII -PHOT_APERTURES 8 -DETECT_MINAREA 5 -DETECT_THRESH 1.5 -ANALYSIS_THRESH 1 -FILTER_NAME {conv} -DEBLEND_NTHRESH 64 -DEBLEND_MINCONT 0.0001 -BACK_SIZE 150 -BACK_FILTERSIZE 3 -BACKPHOTO_TYPE LOCAL -BACKPHOTO_THICK 20 -GAIN {gain} -SATUR_LEVEL 50000 -WEIGHT_TYPE MAP_WEIGHT -WEIGHT_IMAGE w.fits -WEIGHT_THRESH 1e-7 -WEIGHT_GAIN Y"
        z = subprocess.run(cmd.split(), cwd=path, capture_output=True)
        if z.returncode:
            raise ValueError(z.stderr[-180:])
        tab = np.loadtxt(path / "c", ndmin=2)
        if len(tab) == 0:
            return np.zeros(len(x), bool), np.full(len(x), np.nan)
        sep0, j = cKDTree(tab[:, :2] - 1).query(np.c_[x, y])
        return sep0 < 2, np.where(sep0 < 2, tab[j, 2], np.nan)


def run(i):
    fn = Path(f"private/image/{i}.npz")
    if fn.exists():
        return
    try:
        c = dict(np.load(f"private/chips/{i}.npz"))
        a = dict(np.load(f"private/cat/{i}.npz"))
        d = dict(np.load(f"private/deep/{i}.npz"))
        h = json.loads(str(a["meta"]))
        gain = h["GAIN"]
        zp = h["CCDZP"]
        C = h["APER08"]
        rng = np.random.default_rng(732100 + i)
        psfs = empirical(c["image"], c["mask"], c["X"], c["Y"], a)
        out = []
        rec = []

        def tree(x, y, ok):
            ix = np.isfinite(x + y) & ok
            return cKDTree(np.c_[x[ix], y[ix]])

        deep = tree(d["x"], d["y"], True)
        db = tree(d["x"], d["y"], d["G"] < 15)
        det = tree(a["X_Win"] - 1, a["Y_Win"] - 1, True)
        bright = tree(a["X_Win"] - 1, a["Y_Win"] - 1, a["Mag_Aper4"] < 15)
        for k, (pic, bad, u, v) in enumerate(zip(c["image"], c["mask"], c["X"], c["Y"])):
            z = np.zeros(pic.shape, bool)
            gx = d["x"] - u
            gy = d["y"] - v
            yy, xx = np.mgrid[-6:7, -6:7]
            off = xx**2 + yy**2 <= 36
            sel = (gx > -6) & (gx < 518) & (gy > -6) & (gy < 518)
            z[
                np.clip(np.rint(gy[sel]).astype(int)[:, None] + yy[off], 0, 511),
                np.clip(np.rint(gx[sel]).astype(int)[:, None] + xx[off], 0, 511),
            ] = True
            yy, xx = np.mgrid[38:475:17, 38:475:17]
            x = xx.ravel() + rng.integers(-3, 4, xx.size)
            y = yy.ravel() + rng.integers(-3, 4, yy.size)
            xy = np.c_[x + u, y + v]
            r = forced(pic, bad, x, y, z)
            v0 = r[:, 4] > 0
            od = det.query(xy)[0]
            ob = bright.query(xy)[0]
            gd = deep.query(xy)[0]
            gb = db.query(xy)[0]
            old = (od > 8) & (ob > 50)
            ind = (gd > 10) & (gb > 50)
            mesh = sep.Background(pic, mask=bad, bw=150, bh=150, fw=3, fh=3)
            r = np.column_stack([r, r[:, 6] - mesh.back()[y, x] * r[:, 5]])
            for key, ok in enumerate(
                [
                    v0,
                    v0 & old,
                    v0 & ind,
                    v0 & ind & old,
                    v0 & (od > 16) & (ob > 50),
                    v0 & ind & ~old,
                ]
            ):
                row = [i, k + 1, u + 256, v + 256, key, ok.sum()]
                for j in [0, 1, 2, 3, 7]:
                    f = r[ok, j]
                    q = np.nanpercentile(f, [16, 50, 84]) if len(f) > 5 else [np.nan] * 3
                    row.extend([q[1], width(f), q[1] - q[0], q[2] - q[1]])
                out.append(row)
            if not jobs.at[i, "sampled"] or k not in psfs:
                continue
            ps, nt, nh, hold = psfs[k]
            yy, xx = np.mgrid[44:470:53, 44:470:53]
            x = xx.ravel() + rng.uniform(-4, 4, xx.size)
            y = yy.ravel() + rng.uniform(-4, 4, yy.size)
            xy = np.c_[x + u, y + v]
            ok = (deep.query(xy)[0] > 10) & (db.query(xy)[0] > 50)
            x = x[ok]
            y = y[ok]
            if not len(x):
                continue
            noise = width(r[v0 & ind, 3])
            if not np.isfinite(noise) or noise <= 0:
                continue
            X, Y = np.rint([x, y]).astype(int)
            wt = weights(x - X, y - Y)
            stamps = np.stack(
                [np.maximum(shift(ps, (b, a), order=3), 0) for a, b in zip(x - X, y - Y)]
            )
            rr = np.arange(-18, 19)
            stamps /= stamps[:, np.hypot(rr[:, None], rr) <= 9].sum(1)[:, None, None]
            core = stamps[:, 13:24, 13:24]
            frac = (core * wt).sum((1, 2))
            eta = (core * wt**2).sum((1, 2)) / frac
            K = 25 * np.median(eta) / gain
            F = (K + np.sqrt(K * K + 100 * noise**2)) / 2
            level = rng.permutation(np.arange(len(x)) % 8)
            f18 = np.where(level == 7, 0, F * 10 ** (-0.4 * delta[level]) / np.median(frac))
            image = pic.copy()
            draws = rng.poisson(stamps * f18[:, None, None] * gain) / gain
            for j in range(len(x)):
                image[Y[j] - 18 : Y[j] + 19, X[j] - 18 : X[j] + 19] += draws[j]
            s = forced(image, bad, x, y, z)
            detection, flux = blind(image, bad, gain, x, y)
            for j in np.where(s[:, 4] > 0)[0]:
                rec.append(
                    [
                        i,
                        k + 1,
                        x[j] + u + 1,
                        y[j] + v + 1,
                        level[j],
                        f18[j],
                        frac[j],
                        eta[j],
                        noise,
                        s[j, 3],
                        s[j, 0],
                        int(detection[j]),
                        flux[j],
                        nt,
                        nh,
                        hold,
                    ]
                )
        np.savez(fn, sky=np.array(out), inj=np.array(rec).reshape(-1, 16))
    except Exception:
        print("FAIL", i, traceback.format_exc()[-480:], flush=True)


if __name__ == "__main__":
    tasks = set(jobs.index[jobs.old | jobs.sampled])
    with ProcessPoolExecutor(int(os.getenv("SLURM_CPUS_PER_TASK", 3))) as pool:
        while tasks:
            todo = [
                i
                for i in tasks
                if all(
                    p.exists() and p.stat().st_mtime < time.time() - 4
                    for p in [Path(f"private/deep/{i}.npz"), Path(f"private/chips/{i}.npz")]
                )
            ]
            if todo:
                if len(sys.argv) > 1:
                    todo = todo[: int(sys.argv[1])]
                list(pool.map(run, todo))
                tasks -= set(todo)
                print("remain", len(tasks), flush=True)
                if len(sys.argv) > 1:
                    break
            else:
                time.sleep(25)
