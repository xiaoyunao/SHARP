import json, os, platform
from pathlib import Path
import numpy as np, pandas as pd, scipy, astropy, healpy
from parent import load, sha

l = pd.read_csv("inputs/exposure_ledger.csv.gz", low_memory=False)
u = pd.to_datetime(l.mid_utc, format="ISO8601", utc=True)
within = u.between(
    pd.Timestamp("2025-11-15T04:00Z"),
    pd.Timestamp("2026-11-15T04:00Z"),
    inclusive="left",
)
assert (within == l.in_year).all()
std = l.observation_mode.eq("standard_MP") & l.filter_reconciled.eq("W")
assert (std == l.standard_mode).all()
x = l[l.quality]
assert (within & std)[l.quality].all() and x.l2_available.all() and x.l1_present.all()
print(
    l[within & std].exposure_key.nunique(),
    len(x),
    x.field_id.nunique(),
    x.noon_night.nunique(),
    x.actual_exposure_s.describe(),
    x.seeing_arcsec.median(),
)
print(x.groupby("noon_night").size().min())
print("offset", x.filter_reconciled.value_counts())
a = pd.read_parquet("private/audit.parquet")
b = load()
rows = []
for tag, d in [("before", a), ("after", b)]:
    o = d.groupby("key").agg(
        nights=("night_id", "nunique"),
        positions=("eid", "size"),
        fields=("field_id", "nunique"),
        days=("utc", np.ptp),
    )
    for label, w in [
        ("nights", 2),
        ("nights", 5),
        ("nights", 10),
        ("positions", 30),
        ("days", 30),
        ("fields", 2),
    ]:
        rows.append(
            dict(
                sample=tag,
                metric=label,
                minimum=w,
                n=(o[label] >= w).sum(),
                denom=len(o),
                fraction=(o[label] >= w).mean(),
            )
        )
pd.DataFrame(rows).to_csv("tables/revisits.csv", index=False)
p = pd.read_parquet("private/after_points.parquet")
q = pd.read_csv("tables/after_comparisons.csv")
d = pd.read_csv("tables/after_blocks.csv.gz")
for k in ["three", "single", "later", "selected"]:
    print(k, q[k].sum())
print(
    "retained single",
    q.qualified_single_selected.sum(),
    q.query("selected and qualified_single_selected").shape,
)
print("same", q.query("selected and qualified_three_selected").shape)
print(
    "flags",
    a.ambiguous.sum(),
    b.ambiguous.sum(),
    "max time",
    (a.utc - a.epoch_mjd).abs().max() * 86400,
)
print(
    "fig5",
    pd.read_csv("plot/data/fig05_d_nightly_offsets_and_counts.csv")
    .describe()
    .loc[["min", "max"]],
)
print("fig1", a.query("input_row==26460")[["key", "sep", "propagated"]])
print("in D", p.number.nunique())
print(
    "unique previous",
    a.key.nunique(),
    "ids completely removed",
    len(set(a.key) - set(b.key)),
)
info = dict(
    software={m.__name__: m.__version__ for m in [np, pd, scipy, astropy, healpy]},
    python=platform.python_version(),
    gross=int(l[within & std].exposure_key.nunique()),
    images=len(x),
    fields=int(x.field_id.nunique()),
    nights=int(x.noon_night.nunique()),
    times=[str(u[l.quality].min()), str(u[l.quality].max())],
    width=float(x.seeing_arcsec.median()),
    reused_names=int(x.file_name.duplicated().sum()),
    duplicate_keys=int(x.duplicated(["night", "file_name"]).sum()),
)
Path("tables/exposure_checks.json").write_text(json.dumps(info, indent=2))
