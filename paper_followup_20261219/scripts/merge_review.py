"""Combine three evidence streams without overwriting human decisions or historic classifications."""

import numpy as np
import pandas as pd
from annual import A, P, T
from pathlib import Path
from collections import Counter
import json

ids = ["night", "trk_sub", "linkage_id"]
a = pd.read_csv(T / "identity_by_track.csv")
obs = pd.read_csv(T / "identity_by_observation.csv.gz")
old = pd.read_csv(P / "hist.csv.gz")
raw = pd.read_parquet(A / "tables/annual_candidate_states.parquet")
raw.night = raw.night.astype(int)
w = raw[raw.science_link].merge(old.drop_duplicates(ids), on=ids, validate="1:1")
w.groupby(["night", "decision", "review_state"]).size().reset_index(
    name="links"
).to_csv(T / "archived_morphology.csv", index=False)
q = old.merge(a[ids + ["case_id", "auto_screen"]], on=ids, validate="m:1")
assert q.auto_screen.eq(q.decision).all()
q = q.merge(
    pd.read_csv(P / "morph.csv")[["night", "trk_sub", "seq", "image", "oid"]],
    left_on=["night", "trk_sub", "image_name", "objID"],
    right_on=["night", "trk_sub", "image", "oid"],
    validate="1:1",
)
q.drop(columns=ids + ["image_name", "image", "objID", "oid"]).to_csv(
    T / "archived_shape_by_detection.csv.gz", index=False
)
controls = pd.read_csv(P / "controls.csv")
assert len(controls) == len(pd.read_csv(P / "control_input.csv"))
print(
    "controls",
    controls.decision.value_counts(),
    controls[["dm", "dspeed"]].abs().median(),
)
controls.to_csv(T / "morphology_controls.csv", index=False)
wamo = json.loads((P / "wamo.json").read_text())
status = {
    k.split()[0]: ",".join(sorted(set(z["status"] for z in v)))
    for g in wamo["found"]
    for k, v in g.items()
}
a["all_wamo_codes"] = a.trk_sub.map(status).fillna("not_returned")
print(a.groupby(["historical_group", "all_wamo_codes"]).size())
n = pd.read_csv(T / "followup_neighbors.csv")
v = (
    n.groupby(["case_id", "tested_neighbor"])
    .agg(
        min_oc=("oc", "min"),
        max_oc=("oc", "max"),
        velocity_error=("rate_vector_error", "first"),
        points=("seq", "size"),
    )
    .reset_index()
)
v = v[(v.max_oc <= 5) & (v.velocity_error <= 1)]
a = a.drop(
    columns=[
        "tested_neighbor",
        "min_oc",
        "max_oc",
        "velocity_error",
        "points",
        "paper_use",
    ],
    errors="ignore",
).merge(v, how="left", on="case_id", validate="1:1")
a["paper_use"] = np.select(
    [
        a.historical_group.eq("morphology_reject"),
        a.iau_designation.notna(),
        a.max_oc.lt(1),
        a.max_oc.le(5),
    ],
    ["shape_reject", "identified", "probable_known", "check_bright_neighbor"],
    default="unresolved",
)
a.to_csv(T / "identity_by_track.csv", index=False)
print(a.groupby("paper_use").agg(n=("case_id", "size"), obs=("n_obs", "sum")))
print(a[a.paper_use == "unresolved"].auto_screen.value_counts())
d = pd.read_csv(T / "asteroid_cones.csv.gz")
d = d.merge(a[["case_id", "iau_designation"]], on="case_id", suffixes=("", "_track"))
for name, key in [("pinned", "old"), ("current", "later")]:
    t = d[(d.snapshot == name) & (d.id1 == d.iau_designation_track) & d.id1.notna()]
    keep = ["case_id", "seq", "dist1", "dx", "dy", "v1", "computed", "arc"]
    detail = t[keep].rename(columns={k: key + "_" + k for k in keep[2:]})
    obs = obs.drop(columns=detail.columns[2:], errors="ignore").merge(
        detail, on=["case_id", "seq"], how="left", validate="1:1"
    )
obs.to_csv(T / "identity_by_observation.csv.gz", index=False)
print(obs.old_dist1.count(), obs.later_dist1.count())
