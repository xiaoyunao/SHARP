"""Replay the two groups on the same orbit, testing against six archived predictions."""

import numpy as np
import pandas as pd
from propagate import loc
from aleph.Query import Query
from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u
from pathlib import Path

out = []
for tag, path in [
    ("pinned", Path("astorb.dat")),
    ("later", Path("/pipeline/xiaoyunao/known_asteroid/astorb.dat")),
]:
    with open("selected.dat", "wb") as f:
        for row in path.open("rb"):
            if row[:6].strip() == b"282917":
                f.write(row)
    q = Query(
        service="Lowell", filename=str(Path("selected.dat").resolve()), open_db=False
    )
    for r in pd.read_csv("late.csv").itertuples():
        xy = SkyCoord(r.obs_ra_win_deg, r.obs_dec_win_deg, unit="deg")
        a = q.query_mixed_cat(
            field_center=xy,
            radius=90 * u.arcsec,
            epoch=Time(r.epoch_mjd, format="mjd", scale="utc"),
            observer=loc,
            confidence_radius=0.82 * u.deg,
            njobs=1,
        )
        calc = SkyCoord(a["ra"][0], a["dec"][0])
        archive = SkyCoord(r.pred_ra_deg, r.pred_dec_deg, unit="deg")
        out.append(
            dict(
                snapshot=tag,
                source_file=r.source_file,
                epoch_mjd=r.epoch_mjd,
                archive_oc=xy.separation(archive).arcsec,
                replay_oc=xy.separation(calc).arcsec,
                archive_prediction_difference=archive.separation(calc).arcsec,
            )
        )
pd.DataFrame(out).to_csv("later_group.csv", index=False)
