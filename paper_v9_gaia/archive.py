"""Index the complete reference, retaining positions and motions without photometric selection."""

from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import os, sys, numpy as np, pandas as pd
from astropy.io import fits
import healpy as hp

path = Path("/pipeline/ref/healpix")


def read(i):
    f = Path(f"private/tiles/{i}.npy")
    stamp = f.with_suffix(".txt")
    if not stamp.exists():
        with fits.open(path / f"healpix-{i:05d}.fits") as h:
            t = h[1].data
            a = np.rec.fromarrays(
                [
                    t[k].astype("i8" if k == "source_id" else "f8")
                    for k in ["source_id", "ra", "dec", "pmra", "pmdec", "ref_epoch"]
                ],
                names="id,ra,dec,pmra,pmdec,epoch",
            )
            pm = np.hypot(a.pmra, a.pmdec)
            n = len(a)
            in_tile = hp.ang2pix(32, a.ra, a.dec, lonlat=True) == i
            m = t["phot_g_mean_mag"]
            assert np.isfinite(a.ra + a.dec + a.epoch).all() and np.all(a.epoch == 2016)
            vals = [
                i,
                n,
                sum(~in_tile),
                np.isfinite(pm).sum(),
                np.nanmax(pm),
                np.isfinite(m).sum(),
                (m >= 20.8).sum(),
                np.nanmax(m),
            ]
            np.save(f, a)
            stamp.write_text(",".join(map(str, vals)))
    return stamp.read_text()


if __name__ == "__main__":
    jobs = list(range(12288))
    if len(sys.argv) > 1:
        jobs = list(map(int, sys.argv[1:]))
    with ProcessPoolExecutor(int(os.getenv("SLURM_CPUS_PER_TASK", 2))) as pool:
        rows = []
        for s in pool.map(read, jobs):
            rows.append(s)
            if len(rows) % 500 == 0:
                print(len(rows), flush=True)
    print(rows[:2])
    if len(rows) == 12288:
        Path("tables/gaia_tiles.csv").write_text(
            "ring,N,wrong_tile,pm,max_pm,has_G,faint,max_G\n" + "\n".join(rows) + "\n"
        )
        print(pd.read_csv("tables/gaia_tiles.csv").sum())
