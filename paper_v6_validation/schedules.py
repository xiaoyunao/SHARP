"""Conservative cycle attribution by actual local order. Does not retime any exposure."""

import pandas as pd, numpy as np
from collections import defaultdict

l = pd.read_csv("private/exposures.csv")
p = pd.read_csv("private/plans.csv.gz")
p["t"] = (
    pd.to_datetime(p.start_utc, format="mixed", utc=True).dt.as_unit("ns").astype("int64") / 86400e9
    + 40587
)
p.field_id = pd.to_numeric(p.field_id, errors="coerce").fillna(-1).astype(int)


def runs(g):
    # Field words must be executed within a contiguous pass
    for i in range(len(g) - 4):
        h = g.iloc[i : i + 5]
        if np.diff(h.t.values).max() * 86400 < 180 and h.field_id.nunique() >= 4:
            yield h


matches = defaultdict(list)
for n, g in p.groupby("night"):
    words = defaultdict(list)
    for h in runs(g.sort_values("t")):
        if h.cycle_id.nunique() == 1:
            words[tuple(h.field_id)].append((int(h.cycle_id.iloc[0]), h.t.median()))
    for h in runs(l[l.night_id == n].rename(columns={"mjd": "t"}).sort_values("t")):
        cycles = {
            k
            for k, t in words.get(tuple(h.field_id), [])
            if abs(t - h.t.median()) < 1 / 24
        }
        if len(cycles) == 1:
            for j in h.eid:
                matches[j].append(next(iter(cycles)))
block = {j: v[0] for j, v in matches.items() if len(set(v)) == 1}
l["order_block"] = l.eid.map(block)
l.to_csv("private/schedule.csv", index=False)
q = pd.read_parquet("private/sample.parquet")
q["block"] = q.eid.map(block)
g = (
    q.groupby(["number", "night_id"])
    .block.agg(blocks="nunique", order_matched="count")
    .reset_index()
)
v = (
    pd.read_csv("private/visits.csv")
    .merge(g, left_on=["number", "night"], right_on=["number", "night_id"])
    .drop(columns="night_id")
)
v["cause"] = np.select(
    [
        v.fields > 1,
        v.centers > 1,
        v.blocks > 1,
        v.order_matched.eq(v.points) & v.blocks.eq(1),
    ],
    ["overlap", "offset", "second_cycle", "one_cycle"],
    "unassigned",
)
v.to_csv("private/attribution.csv", index=False)
print(len(block), v.query("points>3").groupby("cause").excess.agg(["size", "sum"]))
