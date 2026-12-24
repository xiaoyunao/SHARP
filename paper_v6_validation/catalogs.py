from pathlib import Path
import os, sys, io, csv, time, ctypes as c, struct
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor

root = Path(os.environ["ARCH"])


def base(n):
    return root / ("2025" if n.startswith("2025") else "") / n


def cat(r):
    return r["file_name"].split(".fits")[0] + "_cat.fits.gz"


def data(p):
    b = p.read_bytes()
    import gzip

    return gzip.decompress(b)


def xyz(a, d):
    a, d = np.deg2rad([a, d])
    return np.c_[np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)] * 206264.806


def work(task):
    i, r = task
    p = Path("stars") / f"{i}.npz"
    if p.exists():
        return
    try:
        b = data(base(r["night"]) / "L2" / cat(r))
        with fits.open(io.BytesIO(b)) as h:
            a = h[1].data
            hdr = h[1].header
            x, y = a["X_Win"], a["Y_Win"]
            m = a["Mag_Aper4"]
            err = a["MagErr_Aper4"]
            ok = np.isfinite(x + y + a["RA_Win"] + a["DEC_Win"])
            idx = np.flatnonzero(ok)
            sel = (
                ok
                & (m > 11)
                & (m < 23)
                & (err > 0)
                & (err < 0.5)
                & (x > 50)
                & (x < 9166)
                & (y > 50)
                & (y < 9182)
                & (a["Class_ANN"] > 0.5)
            )
            for col in ["Flag", "Flag_ISO", "Flag_ISO_Num"]:
                sel &= a[col] == 0
            # Deterministic sky-cell thinning, padded boundaries retained
            ra = a["RA_Win"]
            dec = a["DEC_Win"]
            z = (ra * 50) % 1
            w = (dec * 50) % 1
            sel &= (z < 0.15) & (w < 0.32)
            ix = np.flatnonzero(sel)
            tree = cKDTree(np.c_[x[idx], y[idx]])
            dist = tree.query(np.c_[x[ix], y[ix]], k=2)[0][:, 1]
            ix = ix[dist > 10]
            q = ix[a["Flux_Aper4"][ix] > 0]
            zp = hdr.get("CCDZP", np.nan)
            corr = hdr.get("APER08", np.nan)
            dev = m[q] + 2.5 * np.log10(a["Flux_Aper4"][q]) - zp - corr
            meta = [
                len(a),
                len(ix),
                zp,
                corr,
                hdr.get("GAIN", np.nan),
                hdr.get("FWHM", np.nan),
                hdr.get("SKY", np.nan),
                np.nanmedian(dev) if len(q) else np.nan,
            ]
            np.savez(
                p,
                meta=meta,
                pos=np.c_[ra[ix], dec[ix]],
                v=np.c_[
                    m[ix],
                    err[ix],
                    x[ix],
                    y[ix],
                    a["Mag_Aper9"][ix],
                    a["Mag_Aper15"][ix],
                    a["objID"][ix],
                ].astype("f4"),
            )
    except Exception as e:
        print("ERR", i, repr(e), flush=True)


if __name__ == "__main__":
    Path("stars").mkdir(exist_ok=True)
    rows = list(enumerate(csv.DictReader(open("ledger.csv"))))
    # Interleave nights, keeping same-field trips intact
    from collections import defaultdict

    g = defaultdict(list)
    for i, r in rows:
        g[r["noon_night"], r["file_name"].split("_")[2]].append((i, r))
    groups = list(g.values())
    np.random.default_rng(20261224).shuffle(groups)
    start = time.time()
    with ProcessPoolExecutor(int(sys.argv[1])) as pool:
        for j, _ in enumerate(
            pool.map(work, [v for group in groups for v in group], chunksize=3)
        ):
            if j % 250 == 0:
                print(j, time.time() - start)
