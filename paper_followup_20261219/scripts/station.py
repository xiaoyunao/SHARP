"""Read-only inventory of archived masked fields and survey plans, output to scratch."""

import json, gzip, csv, re
from pathlib import Path
from astropy.io import fits
import numpy as np
from scipy.spatial import cKDTree

ROOT = Path("/pipeline/xiaoyunao")
MASK = ROOT / "data/heliolincrr"

from concurrent.futures import ThreadPoolExecutor


def read(file):
    try:
        if file.name.endswith(".gz"):
            with gzip.open(file, "rb") as f:
                block = f.read(57600)
            hdr = {}
            for i in range(2880, len(block), 80):
                k = block[i : i + 8].strip().decode("ascii")
                if k == "END":
                    break
                if k in [
                    "CEN_RA",
                    "CEN_DEC",
                    "MJD",
                    "EXPOSURE",
                    "NAXIS2",
                    "OBSERVAT",
                    "OBSLON",
                    "OBSLAT",
                    "OBSALT",
                    "CRVAL1",
                    "CRVAL2",
                    "EXPSTA",
                ]:
                    hdr[k] = fits.Card.fromstring(block[i : i + 80].decode()).value
            if k == "END" and "MJD" in hdr and "CRVAL1" in hdr:
                return file, hdr
        return file, fits.getheader(file, 1)
    except Exception:
        return file, {}


def inventory():
    with ThreadPoolExecutor(4) as pool, gzip.open("headers.csv.gz", "wt") as f, open(
        "params.csv", "w"
    ) as p, gzip.open("plans.csv.gz", "wt") as a:
        w = csv.writer(f)
        s = csv.writer(p)
        plan = csv.writer(a)
        plan.writerow(["night", "field_id", "start_utc", "cycle_id", "repeat", "mode"])
        s.writerow(
            [
                "night",
                "n_mask",
                "n_groups",
                "tracklet",
                "speed",
                "direction",
                "plan_rows",
                "l2_root",
            ]
        )
        w.writerow(
            [
                "night",
                "source_file",
                "nrows",
                "mjd",
                "exposure",
                "site",
                "lon",
                "lat",
                "alt",
                "grp",
                "group_size",
                "header_error",
            ]
        )
        for n in sorted(Path("nights.txt").read_text().split()):
            base = MASK / n
            log = base / "tracklets_linreproj/make_tracklet.log"
            line = (
                next((x.strip() for x in log.open() if "params:" in x), "")
                if log.exists()
                else ""
            )
            rr = base / "rr_links/rr_summary.json"
            parms = json.loads(rr.read_text()).get("params", {}) if rr.exists() else {}
            pl = ROOT / "survey/runtime/plans" / (n + "_plan.json")
            data = json.loads(pl.read_text()) if pl.exists() else []
            if isinstance(data, dict):
                data = data.get("exposures", [])
            for rec in data:
                plan.writerow(
                    [n]
                    + [
                        rec.get(k)
                        for k in ["field_id", "start_utc", "cycle_id", "repeat", "mode"]
                    ]
                )
            rows = []
            for file, h in pool.map(read, sorted((base / "mask_gaia").glob("*fits*"))):
                if not file.name.endswith((".fits.gz", ".fits")):
                    continue
                try:
                    assert h
                    xy = (h.get("CEN_RA", h["CRVAL1"]), h.get("CEN_DEC", h["CRVAL2"]))
                    rows.append(
                        [
                            n,
                            file.name,
                            h["NAXIS2"],
                            h["MJD"],
                            h["EXPOSURE"],
                            *[
                                h.get(k)
                                for k in ["OBSERVAT", "OBSLON", "OBSLAT", "OBSALT"]
                            ],
                            *xy,
                        ]
                    )
                except Exception as exc:
                    w.writerow([n, file.name] + [""] * 9 + [type(exc).__name__])
            rows.sort(key=lambda r: (r[3] + 15 / 86400, r[1]))
            g = 0
            if rows:
                ra, dec = np.radians([x[-2:] for x in rows]).T
                tree = cKDTree(
                    np.c_[
                        np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)
                    ]
                )
                gs = np.full(len(rows), -1)
                for i in range(len(rows)):
                    if gs[i] != -1:
                        continue
                    ind = tree.query_ball_point(
                        tree.data[i], 2 * np.sin(np.radians(0.25))
                    )
                    gs[ind] = np.where(gs[ind] < 0, g, gs[ind])
                    g += 1
                for r, j in zip(rows, gs):
                    w.writerow(r[:-2] + [j, sum(gs == j), ""])
            roots = [
                Path("/data/processed") / n[:4] / n,
                Path("/data/processed") / n,
                Path("/processed1") / n,
            ]
            s.writerow(
                [
                    n,
                    len(rows),
                    g,
                    line,
                    parms.get("speed_thresh_arcsec_per_hour"),
                    parms.get("direction_thresh_deg"),
                    len(data),
                    next(
                        (str(i) for i, r in enumerate(roots) if (r / "L2").is_dir()),
                        "missing",
                    ),
                ]
            )
            f.flush()
            p.flush()


if __name__ == "__main__":
    inventory()
