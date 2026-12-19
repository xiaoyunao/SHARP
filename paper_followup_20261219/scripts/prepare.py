"""Build scratch inputs for station inventory, stellar diagnostics and exact code import."""

import subprocess
import pandas as pd
from annual import P, A, ledger

l = ledger()
(P / "nights.txt").write_text("\n".join(sorted(l.night.unique())))
for src, name in [
    ("heliolincrr/unknown_morphology.py", "unknown_morphology.py"),
    ("targeted_observing/catalog_names.py", "catalog_names.py"),
    ("outputs/news_release_20261124/candidate_review_crosswalk.csv", "cross.csv"),
]:
    (P / name).write_bytes(
        subprocess.check_output(
            ["git", "show", "c8dbfbbfa34e6144965975afb0a732fc4182f3be:" + src]
        )
    )
x = l[l.night.str.startswith("2025")]
f = (
    x.groupby(["night", "field_id"])
    .agg(
        n=("night", "size"),
        sky=("sky_adu", "median"),
        ra=("center_ra", "std"),
        dec=("center_dec", "std"),
    )
    .reset_index()
)
f = (
    f[(f.n == 3) & (f.ra < 0.05) & (f.dec < 0.05)]
    .sort_values("sky")
    .groupby("night")
    .nth([0, -1])
    .reset_index(drop=True)
)
f["series"] = f.index
x.merge(f, on=["night", "field_id"])[
    ["series", "night", "source_file", "seeing_arcsec", "sky_adu", "limiting_mag"]
].to_csv(P / "photo_fields.csv", index=False)
print(len(f), f.night.nunique())

mask = pd.read_parquet(A / "inputs/known_mask15.parquet")
mask[
    (mask.night.astype(str) == "20260901") & (mask.asteroid_number == "282917")
].to_csv(P / "late.csv", index=False)
