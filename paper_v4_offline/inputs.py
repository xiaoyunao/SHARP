import pandas as pd
from pathlib import Path

A = Path("../paper_revision_20261115")
P = A / "period_analysis/annual_20261218"
ids = ["80605", "104179", "159781", "190434", "194592"]
p = pd.read_parquet(P / "points.parquet")
p = p[p.key.isin(ids)].copy().reset_index(drop=True)
assert p.groupby("key").size().loc[ids].tolist() == [48, 52, 65, 97, 77]
q = (
    pd.read_parquet(A / "inputs/known_matched.parquet")
    .iloc[p.input_row]
    .reset_index(drop=True)
)
assert (q.asteroid_number == p.key).all()
d = pd.concat(
    [
        p,
        q[
            [
                "night",
                "source_file",
                "obj_id",
                "x_win_px",
                "y_win_px",
                "pred_ra_deg",
                "pred_dec_deg",
                "pred_geocentric_distance_au",
            ]
        ],
    ],
    axis=1,
)
d.to_csv("private/five.csv", index=False)
a = pd.read_csv(
    A / "tables/exposure_ledger.csv.gz",
    low_memory=False,
    usecols=["night", "file_name", "noon_night", "quality", "exposure_key", "mid_utc"],
)
a = a[a.quality].copy()
u = pd.to_datetime(a.mid_utc, utc=True, format="ISO8601")
assert (
    a.exposure_key.nunique() == len(a) == 53398
    and u.min() >= pd.Timestamp("2025-11-15T04Z")
    and u.max() < pd.Timestamp("2026-11-15T04Z")
)
assert (
    (u - pd.Timedelta(hours=4)).dt.strftime("%Y%m%d").astype(int)
    == a.noon_night.astype(int)
).all()
# Routing-only exclusions supplied by the author. No evaluation of withheld tracks.
skip = pd.read_csv("private/skip.csv", dtype={"trk_sub": str})
assert not skip.empty
q = pd.read_parquet(
    A / "tables/annual_candidate_states.parquet",
    columns=["night", "trk_sub", "image_names", "objids"],
)
q.night = q.night.astype(int)
block = skip.merge(q, validate="1:1")
with open("private/block.csv", "w") as f:
    for r in block.itertuples():
        for name, i in zip(r.image_names.split(";"), r.objids.split(";")):
            print(
                r.night,
                name.split(".fits")[0] + "_cat.fits.gz",
                int(float(i)),
                sep=",",
                file=f,
            )
a["mid"] = u.astype("int64") / 86400e9 + 40587
z = pd.read_csv(
    A / "tables/exposure_ledger.csv.gz",
    usecols=["center_ra_deg", "center_dec_deg"]
    + [f"l2_corner_{i}_{j}" for i in range(1, 5) for j in ("ra", "dec")],
)
from astropy.coordinates import angular_separation
import numpy as np

a = a.join(
    z.rename(columns={"center_ra_deg": "center_ra", "center_dec_deg": "center_dec"})
)
a["radius"] = np.max(
    [
        np.rad2deg(
            angular_separation(
                *[
                    np.deg2rad(a[c])
                    for c in (
                        "center_ra",
                        "center_dec",
                        f"l2_corner_{i}_ra",
                        f"l2_corner_{i}_dec",
                    )
                ]
            )
        )
        for i in range(1, 5)
    ],
    axis=0,
)
print(a.radius.describe())
a[
    ["night", "file_name", "noon_night", "mid", "center_ra", "center_dec", "radius"]
].to_csv("private/ledger.csv", index=False)
