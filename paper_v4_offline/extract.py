import gzip, sys, os, csv, traceback
from pathlib import Path
import numpy as np
from astropy.io import fits
from concurrent.futures import ProcessPoolExecutor

root = Path(sys.argv[1])


def run(r):
    try:
        base = root / r["night"]
        tag = r["input_row"]
        if Path("pixels/" + tag + ".npz").exists():
            return
        x, y = [round(float(r[k])) - 1 for k in ("x_win_px", "y_win_px")]
        with gzip.open(base / "L1" / r["source_file"].replace("_cat", "")) as f:
            assert fits.Header.fromfile(f)["NAXIS"] == 0
            h = fits.Header.fromfile(f)
            assert (
                h["BITPIX"] == -32
                and h["EXTNAME"] == "IMG"
                and h.get("BSCALE", 1) == 1
                and not h.get("BZERO", 0)
            )
            w = h["NAXIS1"]
            f.seek((y - 18) * w * 4, 1)
            chip = (
                np.frombuffer(f.read(w * 37 * 4), dtype=">f4")
                .reshape(37, w)[:, x - 18 : x + 19]
                .copy()
            )
        with fits.open(base / "L2" / r["source_file"]) as ff:
            t = ff[1].data
            i = np.where(t["objID"] == int(r["obj_id"]))[0].item()
            rad = np.hypot(t["X_Win"] - t["X_Win"][i], t["Y_Win"] - t["Y_Win"][i])
            cols = "objID X_Win Y_Win RA_Win DEC_Win Mag_Aper3 Mag_Aper4 Mag_Aper5 MagErr_Aper4 Flag Flag_ISO Flag_ISO_Num FWHM Class_ANN".split()
            keep = (rad < 32) | (
                (rad < 1700)
                & (t["Mag_Aper4"] > 13)
                & (t["Mag_Aper4"] < 19)
                & (t["Flag"] == 0)
                & (t["Flag_ISO"] == 0)
                & (t["MagErr_Aper4"] < 0.08)
                & (t["Class_ANN"] > 0.7)
            )
            ix = np.flatnonzero(keep)
            ix = ix[np.argsort(rad[ix])[:450]]
            np.savez(
                "pixels/" + tag + ".npz",
                chip=chip,
                start=h["EXPSTA"],
                stop=h["EXPEND"],
                **{k: t[k][ix] for k in cols}
            )
    except Exception as e:
        print(r["input_row"], repr(e), flush=True)


if __name__ == "__main__":
    Path("pixels").mkdir(exist_ok=True)
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(run, list(csv.DictReader(open("private/five.csv")))))
