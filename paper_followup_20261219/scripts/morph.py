"""Station. Re-evaluate only from full L2 / L1. Recover positions independently from masks."""

import pandas as pd
import numpy as np
from astropy.io import fits
from pathlib import Path
import unknown_morphology as m
from station import MASK
from scipy.spatial import cKDTree
import json
from collections import defaultdict


def run():
    q = pd.read_csv("retained_linkages.csv", dtype={"night": str})
    results = []
    for n, b in q.groupby("night"):
        root = next(
            (
                r
                for r in [
                    Path("/data/processed") / n[:4],
                    Path("/data/processed"),
                    Path("/processed1"),
                ]
                if (r / n / "L2").exists()
            ),
            None,
        )
        frames = defaultdict(list)
        for r in b.itertuples():
            for j, (im, oid) in enumerate(
                zip(r.image_names.split(";"), r.objids.split(";"), strict=True)
            ):
                frames[im].append(
                    dict(
                        night=n,
                        trk_sub=r.trk_sub,
                        seq=j,
                        oid=int(oid),
                        image=im,
                        full=root is not None,
                        catalog_bad=None,
                        psf_bad=None,
                    )
                )
        obs = []
        for im, items in frames.items():
            name = im.replace(".fits", "_cat.fits")
            mask = MASK / n / "mask_gaia" / name
            path = root / n / "L2" / name if root else mask
            if path.exists():
                with fits.open(path) as h:
                    tab = h[1].data
                    for rec in items:
                        i = np.where(tab["objID"] == rec["oid"])[0]
                        rec.update(
                            rows=len(i),
                            header_mjd=h[1].header["MJD"],
                            exp=h[1].header["EXPOSURE"],
                        )
                        if len(i) != 1:
                            continue
                        i = i[0]
                        rec.update(
                            ra=tab["RA_Win"][i],
                            dec=tab["DEC_Win"][i],
                            mag=tab["Mag_Aper4"][i],
                            x=tab["X_Win"][i],
                            y=tab["Y_Win"][i],
                            flag=tab["Flag"][i],
                        )
                        if root:
                            a = (
                                root
                                / n
                                / "L4/known_asteroid_parts"
                                / name.replace(".fits.gz", "_all_asteroids.fits")
                            )
                            if a.exists():
                                p = fits.getdata(a)
                                d = (
                                    np.hypot(
                                        (p["ra"] - rec["ra"])
                                        * np.cos(np.deg2rad(rec["dec"])),
                                        p["dec"] - rec["dec"],
                                    )
                                    * 3600
                                )
                                if len(d):
                                    k = np.argmin(d)
                                    rec.update(
                                        pred_id=str(p["number"][k]),
                                        pred_sep=d[k],
                                        pred_v=p["mag"][k],
                                        pred_name=p["name"][k],
                                        pred_epoch=p["epoch"][k],
                                        has5599=bool(np.any(p["number"] == 5599)),
                                    )
            if root:
                cat = m.catalog_frame((str(root), n, im, [r["oid"] for r in items]))[
                    "observations"
                ]
                for rec in items:
                    rec.update(cat[str(rec["oid"])])
            obs.extend(items)
        eligible = {
            t
            for t in b.trk_sub
            if m.majority([r["catalog_bad"] for r in obs if r["trk_sub"] == t])
            == "normal"
        }
        if root:
            for im, items in frames.items():
                todo = [r for r in items if r["trk_sub"] in eligible]
                if not todo:
                    continue
                fit = m.psf_frame((str(root), n, im, [r["oid"] for r in todo]))[
                    "observations"
                ]
                for rec in todo:
                    rec.update(fit[str(rec["oid"])])
        for r in obs:
            same = [i for i in obs if i["trk_sub"] == r["trk_sub"]]
            r["verdict"] = (
                m.decide([i["catalog_bad"] for i in same], [i["psf_bad"] for i in same])
                if root
                else "missing_full_catalog"
            )
        results.extend(obs)
        print(n, len(results), flush=True)
        pd.DataFrame(results).to_csv("morph.csv", index=False)


if __name__ == "__main__":
    run()
