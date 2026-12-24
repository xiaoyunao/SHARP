from collect import *
import healpy as hp, time
from catalogs import xyz
from functools import lru_cache
from astropy.table import Table


@lru_cache(8)
def load(j):
    file = Path(f"private/gaia/{j}.npy")
    if not file.exists():
        with fits.open(f"/pipeline/ref/healpix/healpix-{j:05d}.fits") as h:
            a = h[1].data
            g = a[a["phot_g_mean_mag"] < 20.8]
            keys = "source_id ra dec pmra pmdec phot_g_mean_mag bp_rp phot_g_n_obs phot_g_mean_flux_over_error duplicated_source".split()
            rec = np.rec.fromarrays(
                [g[c].astype("i8" if c == "source_id" else "f8") for c in keys], names=keys
            )
            tmp = file.with_suffix(f".{os.getpid()}.npy")
            np.save(tmp, rec)
            tmp.replace(file)
    return np.load(file, mmap_mode="r")


def project(i):
    r = l.loc[i]
    u = hp.ang2vec(r.center_ra_deg, r.center_dec_deg, lonlat=True)
    ix = hp.query_disc(32, u, np.deg2rad(2.2), inclusive=True)
    center = xyz(r.center_ra_deg, r.center_dec_deg)[0]
    parts = []
    for j in ix:
        z = load(j)
        m = (np.abs(z["dec"] - r.center_dec_deg) < 2.25) & (
            np.abs((z["ra"] - r.center_ra_deg + 180) % 360 - 180) < 3.4
        )
        parts.append(z[m])
    g = np.concatenate(parts).view(np.recarray)
    dt = (r.mjd - 57388) / 365.25
    ra = g.ra + dt * np.nan_to_num(g.pmra) / 3.6e6 / np.cos(np.deg2rad(g.dec))
    de = g.dec + dt * np.nan_to_num(g.pmdec) / 3.6e6
    return g, ra, de


def process(i):
    try:
        a = dict(np.load(f"private/cat/{i}.npz"))
        b = json.loads(str(a["meta"]))
        w = WCS(fits.Header.fromstring(str(a["wcs"])))
        g, ra, de = project(i)
        X, Y = w.all_world2pix(ra, de, 1, quiet=True)
        ok = (X > 0) & (X < 9216) & (Y > 0) & (Y < 9232)
        if i in jobs.index and (jobs.at[i, "sampled"] or jobs.at[i, "old"]):
            np.savez(f"private/deep/{i}.npz", x=X[ok] - 1, y=Y[ok] - 1, G=g.phot_g_mean_mag[ok])
        x = a["X_Win"]
        y = a["Y_Win"]
        m = a["Mag_Aper4"]
        sel = (
            (x > 25)
            & (x < 9191)
            & (y > 25)
            & (y < 9207)
            & (m > 11.8)
            & (m < 19.5)
            & (a["MagErr_Aper4"] < 0.15)
            & (a["MagErr_Aper4"] > 0)
            & (a["Class_ANN"] > 0.5)
            & np.isfinite(x + y + a["RA_Win"] + a["DEC_Win"])
        )
        for k in ["Flag", "Flag_ISO", "Flag_ISO_Num"]:
            sel &= a[k] == 0
        ix = np.flatnonzero(sel)
        xy = np.c_[x, y]
        tree = cKDTree(xy[np.isfinite(x + y)])
        near = tree.query(xy[ix], k=2)[0][:, 1]
        dist, j = cKDTree(xyz(ra, de)).query(xyz(a["RA_Win"][ix], a["DEC_Win"][ix]), k=2)
        j = j[:, 0]
        c = g.bp_rp[j] - 0.340674898
        W = (
            g.phot_g_mean_mag[j]
            + 0.1136777774
            + np.polyval([-0.03971196, 0.19464851, -0.11042587, -0.03542586], c)
        )
        amp = np.sqrt(g.phot_g_n_obs[j]) / g.phot_g_mean_flux_over_error[j]
        good = (
            (dist[:, 0] < 0.8)
            & (dist[:, 1] > 4)
            & (near > 10)
            & (g.duplicated_source[j] == 0)
            & (amp > 0)
            & (amp < 0.12)
            & (g.phot_g_n_obs[j] > 8)
            & (np.abs(g.pmra[j]) + np.abs(g.pmdec[j]) < 150)
            & (c > 0.5)
            & (c < 2.5)
            & (W > 12)
            & (W < 19.5)
        )
        dx = np.hypot(X[j] - x[ix], Y[j] - y[ix])

        def pix(x, y):
            r, d = w.all_pix2world(x, y, 1)
            return xyz(r, d)

        aa = pix(x[ix], y[ix])
        area = np.linalg.norm(
            np.cross(pix(x[ix] + 1, y[ix]) - aa, pix(x[ix], y[ix] + 1) - aa), axis=1
        )
        z = pd.DataFrame(
            dict(
                eid=i,
                ix=ix,
                star=g.source_id[j],
                W=W,
                color=c + 0.340674898,
                amp=amp,
                sep=dist[:, 0],
                dx=dx,
                near=near,
                x=x[ix],
                y=y[ix],
                area=area,
                seeing=a["FWHM"][ix],
                ann=a["Class_ANN"][ix],
            )
        )
        for k in [3, 4, 5, 9, 15]:
            z[f"m{k}"] = a[f"Mag_Aper{k}"][ix]
            z[f"e{k}"] = a[f"MagErr_Aper{k}"][ix]
            z[f"c{k}"] = b[f"APER{2*k:02d}"]
        z["closure"] = m[ix] + 2.5 * np.log10(a["Flux_Aper4"][ix]) - 22.5
        z["eratio"] = z.e4 * a["Flux_Aper4"][ix] / a["FluxErr_Aper4"][ix] * np.log(10) / 2.5
        z = z[good]
        z = z[~z.star.duplicated(False)]
        z.to_parquet(f"private/anchors/{i}.parquet", index=False)
    except Exception:
        print("FAIL", i, traceback.format_exc()[-500:], flush=True)


if __name__ == "__main__":
    for f in ["deep", "anchors"]:
        Path("private/" + f).mkdir(exist_ok=True)
    seen = set(int(p.stem) for p in Path("private/anchors").glob("*.parquet"))
    with ProcessPoolExecutor(int(os.getenv("SLURM_CPUS_PER_TASK", 4))) as pool:
        while len(seen) < len(jobs):
            todo = [
                int(p.stem)
                for p in Path("private/cat").glob("*.npz")
                if int(p.stem) in jobs.index
                and int(p.stem) not in seen
                and p.stat().st_mtime < time.time() - 5
            ]
            if len(todo):
                list(pool.map(process, todo))
                seen.update(todo)
                print(len(seen), flush=True)
                if len(sys.argv) > 1:
                    break
            else:
                time.sleep(20)
