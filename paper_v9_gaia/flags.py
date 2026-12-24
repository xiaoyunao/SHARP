from astropy.io import fits
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import pandas as pd, numpy as np


def get(n):
    p = (
        Path("/processed1/2025" if n.startswith("2025") else "/processed1")
        / n
        / "L4"
        / f"{n}_matched_asteroids.fits"
    )
    if not p.exists():
        print("missing", n)
        return
    a = fits.getdata(p, 1)
    return pd.DataFrame(
        {
            k: a[k].astype(str if k in ["source_file", "name"] else float)
            for k in [
                "source_file",
                "name",
                "objID",
                "Flag",
                "Flag_ISO",
                "Flag_ISO_Num",
                "Mag_Aper4",
                "Mag_Aper3",
                "Mag_Aper5",
                "Mag_PSF",
                "MagErr_PSF",
            ]
        }
    ).assign(night=n)


if __name__ == "__main__":
    d = pd.read_parquet("annual/inputs/known_matched.parquet", columns=["night"])
    with ProcessPoolExecutor(6) as p:
        t = pd.concat(p.map(get, d.night.astype(str).unique()), ignore_index=True)
    print(len(d), len(t))
    t.to_parquet("private/flags.parquet")
