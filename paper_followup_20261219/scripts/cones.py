"""Trace consistent full-arc neighbors through an independent prediction service."""

from annual import P, T
from ephem import query, data, offsets
import pandas as pd
import numpy as np

v = data()
tracks = pd.read_csv(T / "identity_by_track.csv")
pub = []
for tag in ["pinned", "current"]:
    x = pd.read_csv(P / (tag + ".csv"))
    a = x.merge(
        tracks[
            ["case_id", "trk_sub", "historical_group", "auto_screen", "iau_designation"]
        ],
        validate="m:1",
    )
    for k in ["id1", "id2"]:
        a[k] = a[k].str.replace(r"\.0$", "", regex=True)
    a["within_mask"] = a.dist1.le(1.5) & a.v1.lt(22.5)
    pub.append(a.drop(columns="trk_sub"))
pd.concat(pub).to_csv(T / "asteroid_cones.csv.gz", index=False)
checks = []
for tid, b in a.groupby("trk_sub"):
    if b.id1.nunique() != 1 or b.id1.isna().any() or b.iau_designation.notna().any():
        continue
    obj = b.id1.iloc[0]
    x = v[v.trk_sub.eq(tid)].sort_values("mid").reset_index(drop=True)
    try:
        y = query(obj + ";", x.mid)
    except Exception as e:
        print(obj, e)
        continue
    y["dx"], y["dy"], y["oc"] = offsets(x, y)
    y["case_id"] = b.case_id.iloc[0]
    y["tested_neighbor"] = obj
    y["seq"] = x.seq
    dt = (x.mid.iloc[-1] - x.mid.iloc[0]) * 24
    y["rate_vector_error"] = (
        np.hypot(y.dx.iloc[-1] - y.dx.iloc[0], y.dy.iloc[-1] - y.dy.iloc[0]) / dt
    )
    y["measured_W"] = x.mag
    print(
        tid,
        obj,
        y.oc.min(),
        y.oc.max(),
        y.rate_vector_error.iloc[0],
        x.mag.median(),
        y.v.median(),
    )
    checks.append(y.drop(columns=["a", "d", "sb"]))
pd.concat(checks).to_csv(T / "followup_neighbors.csv", index=False)
