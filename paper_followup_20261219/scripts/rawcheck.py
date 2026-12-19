"""Read a systematic subsample of raw headers. No telemetry is modified."""

import csv
from pathlib import Path
from astropy.io import fits
import numpy as np

with open("raw_sample.csv", "w") as f:
    writer = csv.writer(f)
    writer.writerow(
        "night file expsta expend duration lst site lon lat alt nx ny".split()
    )
    for n in Path("nights.txt").read_text().split():
        p = Path("/data/raw")
        if n.startswith("2025"):
            p = p / "2025"
        files = sorted((p / n / "OBJ").glob("OBJ_MP_*.fits"))
        if not files:
            continue
        for j in np.unique(np.linspace(0, len(files) - 1, 10).astype(int)):
            h = fits.getheader(files[j])
            writer.writerow(
                [n, files[j].name]
                + [
                    h.get(k)
                    for k in [
                        "EXPSTA",
                        "EXPEND",
                        "EXPOSURE",
                        "OBLST",
                        "OBSERVAT",
                        "OBSLON",
                        "OBSLAT",
                        "OBSALT",
                        "NAXIS1",
                        "NAXIS2",
                    ]
                ]
            )
