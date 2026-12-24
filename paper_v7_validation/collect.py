from prep import *
from astropy.io import fits
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
import sys, os, traceback, json
from astropy.wcs import WCS
import warnings

warnings.filterwarnings("ignore")
jobs = pd.read_csv("tables/jobs.csv").set_index("eid")
p = pd.read_parquet("private/epochs.parquet")
p = p[p.number.isin(ids)]


def root(i):
    n = str(l.at[i, "night"])
    return Path("/processed1") / ("2025" if n.startswith("2025") else "") / n


def work(i, only_catalog=False):
    d = Path(f"private/cat/{i}.npz")
    ch = Path(f"private/chips/{i}.npz")
    try:
        r = l.loc[i]
        name = r.file_name.split(".")[0]
        if d.exists():
            try:
                np.load(d)["objID"]
            except Exception:
                d.unlink()
        if not d.exists():
            with fits.open(root(i) / "L2" / (name + "_cat.fits.gz"), memmap=False) as h:
                t = h[1].data
                b = h[1].header
                cols = (
                    "objID X_Win Y_Win RA_Win DEC_Win Flag Flag_ISO Flag_ISO_Num Class_ANN FWHM".split()
                    + [s + str(j) for j in [3, 4, 5, 9, 15] for s in ["Mag_Aper", "MagErr_Aper"]]
                    + ["Flux_Aper4", "FluxErr_Aper4"]
                )
                meta = {
                    x: b[x]
                    for x in ["CCDZP", "GAIN", "SKY", "FWHM"]
                    + [f"APER{j:02d}" for j in [6, 8, 10, 18, 30]]
                }
                np.savez(
                    d,
                    **{
                        c: t[c].astype("f8" if c in ["RA_Win", "DEC_Win"] else "f4") for c in cols
                    },
                    meta=json.dumps(meta),
                    wcs=WCS(b).to_header(relax=True).tostring(),
                )
        if only_catalog:
            return
        k = jobs.loc[i]
        if ch.exists():
            try:
                np.load(ch)
                return
            except Exception:
                ch.unlink()
        a = np.load(d)
        x = a["X_Win"] - 1
        y = a["Y_Win"] - 1
        rng = np.random.default_rng(567 + i)
        out = {}
        with fits.open(root(i) / "L1" / (name + ".fits.gz"), memmap=False) as h:
            im = h["IMG"].data
            flag = h["FLG"].data
            if k.sampled or k.old:
                # One random subfield per channel, with a common border for independent sky estimates
                X = np.arange(16) % 8 * 1152 + rng.integers(0, 641, 16)
                Y = np.arange(16) // 8 * 4616 + rng.integers(0, 4105, 16)
                for data, c in [(im, "image"), (flag, "mask")]:
                    out[c] = np.stack(
                        [data[v : v + 512, u : u + 512] for u, v in zip(X, Y)]
                    ).astype("f4" if c == "image" else "bool")
                out.update(X=X, Y=Y)
            if k.target or k.pair:
                xy = np.c_[x, y]
                ok = np.isfinite(x + y)
                tree = cKDTree(xy[ok])
                good = (
                    ok
                    & (x > 22)
                    & (x < 9193)
                    & (y > 22)
                    & (y < 9209)
                    & (a["Flag"] == 0)
                    & (a["Class_ANN"] > 0.7)
                    & (a["Mag_Aper4"] > 13)
                    & (a["Mag_Aper4"] < 17.5)
                    & (a["MagErr_Aper4"] < 0.05)
                )
                z = np.flatnonzero(good)
                z = z[tree.query(xy[z], k=2)[0][:, 1] > 22]
                ii = list(rng.choice(z, min(len(z), 500), replace=False))
                for t in p[p.eid == i].itertuples():
                    ix = np.flatnonzero(a["objID"] == int(t.obj_id)).item()
                    assert (
                        abs(a["Mag_Aper4"][ix] - t.mag_aper4) < 0.0001
                        and np.hypot(x[ix] + 1 - t.x_win_px, y[ix] + 1 - t.y_win_px) < 0.02
                    )
                    ii.extend(z[np.argsort(np.hypot(x[z] - x[ix], y[z] - y[ix]))[:90]])
                    ii.append(ix)
                ii = np.unique(ii).astype(int)
                u, v = np.rint(xy[ii]).astype(int).T
                yy, xx = np.mgrid[-18:19, -18:19]
                if len(ii):
                    I = (v[:, None, None] + yy, u[:, None, None] + xx)
                    out.update(ix=ii, patch=im[I].astype("f4"), bad=flag[I] != 0)
            np.savez(ch, **out)
    except Exception as e:
        print("FAIL", i, traceback.format_exc()[-360:], flush=True)


if __name__ == "__main__":
    tasks = jobs.index.to_list()
    if len(sys.argv) > 1:
        tasks = [int(k) for k in sys.argv[1:]]
    with ProcessPoolExecutor(int(os.getenv("SLURM_CPUS_PER_TASK", 3))) as pool:
        for j, _ in enumerate(pool.map(work, tasks)):
            if j % 50 == 0:
                print("done", j, flush=True)
