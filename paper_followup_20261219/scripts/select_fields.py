"""Enumerate the full accessible three-visit field stratum, independent of linkage outcome."""

import pandas as pd
from annual import I, P, T, D, object_key
from replay_frozen_recovery import normalize_obj_id

u = pd.read_parquet(P / "triples.parquet")
h = pd.read_csv(P / "headers.csv.gz", dtype={"night": str})
fields = ["night", "f0", "f1", "f2"]
c = u[u.mu.lt(10) & u.mag.ge(10) & u.mag.lt(21)].copy()
d = c.drop_duplicates(fields).copy()
for j in range(3):
    d = d.merge(
        h[["night", "source_file", "grp", "group_size", "nrows"]].rename(
            columns={
                "source_file": "f" + str(j),
                "grp": "g" + str(j),
                "group_size": "k" + str(j),
                "nrows": "n" + str(j),
            }
        ),
        how="left",
        validate="m:1",
    )
d["selection"] = "complete"
d.loc[d.k0.ne(3), "selection"] = "other_visit_count"
d.loc[d.g0.ne(d.g2) | d.g1.ne(d.g0), "selection"] = "different_groups"
d.loc[d[["g0", "g1", "g2"]].isna().any(axis=1), "selection"] = "missing_archive"
d["density"] = (d.n0 + d.n1 + d.n2) / 3
d["quarter"] = 1 + (d.night.str[4:6].astype(int) - 1) // 3
d["probability"] = d.selection.eq("complete").astype(int)
z = c.merge(d[fields + ["selection"]], on=fields)
print(z.selection.value_counts())
z.groupby("selection").agg(
    target_nights=("sid", "size"), hit=("hit", "sum"), nights=("noon_night", "nunique")
).to_csv(T / "replay_scope.csv")
d = d[d.selection.eq("complete")].reset_index(drop=True)
d[fields + ["quarter", "density", "probability"]].to_csv(P / "draw.csv", index=False)
v = u.merge(d[fields], on=fields, validate="m:1")
v[["sid", "night", "f0", "o0", "o1", "o2", "mu", "mag", "hit"]].to_csv(
    P / "truth.csv", index=False
)
q = pd.read_parquet(I / "known_mask15.parquet")
q["night"] = q.night.astype(str)
q = q.merge(
    d.melt("night", ["f0", "f1", "f2"], value_name="source_file"),
    on=["night", "source_file"],
    validate="m:1",
)
q["oid"] = q.obj_id.map(normalize_obj_id)
q["label"] = pd.factorize(object_key(q))[0] + 1
q = q[["night", "source_file", "oid", "label"]].drop_duplicates()
q.loc[q.duplicated(["night", "source_file", "oid"], keep=False), "label"] = -1
q.to_csv(P / "lookup.csv.gz", index=False)
print(len(d), len(v), v.mu.lt(5).sum())
