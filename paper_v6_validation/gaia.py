"""Read-only Gaia epoch check on thinned detector measurements."""

import os, sys, csv, time, gzip
from pathlib import Path
import healpy as hp
import pandas as pd, numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
from catalogs import xyz, cat

a = pd.read_csv("ledger.csv").rename(
    columns={"center_ra_deg": "center_ra", "center_dec_deg": "center_dec", "mjd": "mid"}
)
from collections import defaultdict

blocked = defaultdict(set)
if sys.argv[1] != "prefetch":
    ids = {(str(r.night), cat(r._asdict())): r.Index for r in a.itertuples()}
    for r in csv.DictReader(gzip.open("private/known.csv.gz", "rt")):
        f, j = r["member"].split(":")
        if (r["night"], f) in ids:
            blocked[ids[r["night"], f]].add(int(j))


def gettile(i):
    dest = Path("tiles") / f"{i}.npy"
    if dest.exists():
        return
    with fits.open(Path(os.environ["GAIA"]) / f"healpix-{i:05d}.fits") as h:
        t = h[1].data
        # Buffer around the deterministic sampling cells for proper motion and isolation
        sel = ((t["ra"] * 50 + 0.06) % 1 < 0.27) & ((t["dec"] * 50 + 0.06) % 1 < 0.44)
        q = t[sel]
        names = "source_id ra dec pmra pmdec phot_g_mean_mag bp_rp phot_g_n_obs phot_g_mean_flux_over_error duplicated_source".split()
        out = np.rec.fromarrays(
            [q[c].astype("int64" if c == "source_id" else "float64") for c in names],
            names=names,
        )
        np.save(dest, out)


def reduce(files):
    tile, files = files
    loc = Path("matched") / f"{tile}.parquet"
    if loc.exists():
        return
    q = pd.concat([pd.read_parquet(f, filters=[("tile", "=", tile)]) for f in files])
    q = q[q.tile == tile]
    g = np.load(f"tiles/{tile}.npy").view(np.recarray)
    if len(g) < 2:
        return
    # Tree at J2026.0. Apply the residual sub-year displacement at each epoch.
    pm = np.nan_to_num(g.pmra) / 3.6e6 / np.cos(np.deg2rad(g.dec))
    pn = np.nan_to_num(g.pmdec) / 3.6e6
    ra = g.ra + 10 * pm
    dec = g.dec + 10 * pn
    tree = cKDTree(xyz(ra, dec))
    d, j = tree.query(xyz(q.ra.values, q.dec.values), k=2)
    j = j[:, 0]
    dt = (a.mid.values[q.eid] - 61041.5) / 365.25
    dr = np.linalg.norm(
        xyz(q.ra.values, q.dec.values) - xyz(ra[j] + dt * pm[j], dec[j] + dt * pn[j]),
        axis=1,
    )
    x = g.bp_rp[j] - 0.340674898
    w = (
        g.phot_g_mean_mag[j]
        + 0.1136777774
        + np.polyval([-0.03971196, 0.19464851, -0.11042587, -0.03542586], x)
    )
    amp = np.sqrt(g.phot_g_n_obs[j]) / g.phot_g_mean_flux_over_error[j]
    use = (
        (dr < 0.8)
        & (d[:, 1] > 4)
        & (g.duplicated_source[j] == 0)
        & np.isfinite(g.pmra[j] + g.pmdec[j])
        & (abs(g.pmra[j]) + abs(g.pmdec[j]) < 150)
        & (x > 0.5)
        & (x < 2.5)
        & (w > 12)
        & (w < 21)
        & (amp < 0.12)
        & (amp > 0)
        & (g.phot_g_n_obs[j] > 8)
    )
    q = q.assign(star=g.source_id[j], wref=w, color=g.bp_rp[j], resid=dr, amp=amp)[use]
    q = q[~q.duplicated(["eid", "star"], False)]
    q.drop(columns=["ra", "dec", "tile"]).to_parquet(loc, index=False)


def readblock(group):
    idx, files = group
    file = Path("parts") / f"{idx}.parquet"
    frames = []
    meta = []
    for fn in files:
        i = int(fn.stem)
        z = np.load(fn)
        meta.append([i, *z["meta"]])
        pos = z["pos"]
        v = z["v"]
        f = pd.DataFrame(v, columns=["mag", "error", "x", "y", "m18", "m30", "oid"])
        f["eid"] = i
        f["ra"] = pos[:, 0]
        f["dec"] = pos[:, 1]
        f["tile"] = hp.ang2pix(32, f.ra.values, f.dec.values, lonlat=True)
        frames.append(f[~f.oid.isin(blocked[i])])
    q = pd.concat(frames, ignore_index=True)
    q.sort_values("tile").to_parquet(file, index=False, row_group_size=4096)
    return meta, {int(t): file for t in q.tile.unique()}


if __name__ == "__main__":
    for d in ["parts", "tiles", "matched"]:
        Path(d).mkdir(exist_ok=True)
    with ProcessPoolExecutor(3) as pool:
        if sys.argv[1] == "prefetch":
            tiles = set()
            for r in a.itertuples():
                tiles.update(
                    hp.query_disc(
                        32,
                        hp.ang2vec(r.center_ra, r.center_dec, lonlat=True),
                        np.deg2rad(2.2),
                        inclusive=True,
                    )
                )
            print(len(tiles))
            for j, _ in enumerate(pool.map(gettile, sorted(tiles))):
                if j % 500 == 0:
                    print(j, flush=True)
        else:
            from collections import defaultdict

            files = sorted(
                f
                for f in Path("stars").glob("*.npz")
                if f.stat().st_mtime < time.time() - 2
            )
            if sys.argv[1] == "smoke":
                files = files[:300]
            groups = defaultdict(list)
            meta = []
            for m, tiles in pool.map(
                readblock, [(j, files[j : j + 100]) for j in range(0, len(files), 100)]
            ):
                meta.extend(m)
                for t, p in tiles.items():
                    groups[t].append(p)
            pd.DataFrame(
                meta,
                columns="eid detected thinned zp c8 gain fwhm sky raw_identity".split(),
            ).to_csv("private/meta.csv", index=False)
            list(pool.map(gettile, sorted(groups)))
            list(pool.map(reduce, groups.items()))
