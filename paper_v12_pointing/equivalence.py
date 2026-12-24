"""Check intact-night mask membership, independent replay and 2025 mirror spot checks."""

import hashlib, json, os, sys
import numpy as np
from graph import check_replay, root, base
from astropy.io import fits
from pathlib import Path
from heliolincrr.pointing_check import COLUMNS, HEADER


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    check_replay()
    n = "20260404"
    d = Path("private/replay") / n / "mask_gaia"
    ref = root / n / "mask_gaia"
    assert sorted(p.name for p in d.glob("*.gz")) == sorted(
        p.name for p in ref.glob("*.gz")
    )
    rows = 0
    for p in sorted(d.glob("*.gz")):
        with fits.open(p) as f, fits.open(ref / p.name) as g:
            for k in COLUMNS:
                np.testing.assert_equal(f[1].data[k], g[1].data[k])
            for k in HEADER:
                np.testing.assert_equal(f[1].header[k], g[1].header[k])
            rows += len(f[1].data)
    print("mask rows", rows, flush=True)
    if not os.environ.get("MIRROR"):
        return
    jobs = [
        j for j in json.loads(Path("private/jobs.json").read_text()) if j[0] < "2026"
    ]
    for n, f, ids in [jobs[0], jobs[len(jobs) // 2], jobs[-1]]:
        for level, name in [("L1", f.replace("_cat.fits", ".fits")), ("L2", f)]:
            path = Path(n) / level / name
            h = sha(base(n) / path)
            assert sha(Path(os.environ["MIRROR"]) / "2025" / path) == h
            print("mirror", n, level, h, flush=True)


if __name__ == "__main__":
    main()
