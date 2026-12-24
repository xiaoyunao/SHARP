from pathlib import Path
import numpy as np, pandas as pd

ids = [80605, 104179, 159781, 190434, 194592, 92554, 197072]
l = pd.read_csv("base/ledger.csv.gz", low_memory=False).set_index("eid")
if __name__ == "__main__":
    p = pd.read_parquet("private/sample.parquet")
    q = pd.read_parquet("annual/inputs/known_matched.parquet").iloc[p.input_row]
    assert (q.asteroid_number.values == p.key.values).all() and (
        q.source_file.str.split(".fits").str[0].str[:-4].values
        == p.file_name.str.split(".fits").str[0].values
    ).all()
    for c in "x_win_px y_win_px obj_id pred_geocentric_distance_au".split():
        p[c] = q[c].values
    assert (
        len(p) == 52271
        and not p.duplicated(["number", "eid"]).any()
        and abs(p.utc - l.mjd.loc[p.eid].values).max() * 86400 < 0.01
    )
    p.to_parquet("private/epochs.parquet")
    a = p[p.number.isin(ids)]
    print(
        a.groupby("number").agg(
            N=("eid", "size"),
            n=("night_id", "nunique"),
            f=("field_id", "nunique"),
            T=("utc", np.ptp),
        )
    )
    rng = np.random.default_rng(7509)
    rows = []
    for n, g in l.groupby("night_id"):
        for k, z in enumerate(
            np.array_split(g.sort_values("mjd").index.to_numpy(), min(4, len(g)))
        ):
            rows.append((rng.choice(z), n, k, len(z), 1 / len(z)))
    plan = pd.DataFrame(rows, columns=["eid", "night", "quartile", "weight", "probability"])
    plan.to_csv("tables/design.csv", index=False)
    old = pd.read_csv("base/apertures.csv")
    print(
        len(plan),
        old.n.sum(),
        (old["median"] < 0).sum(),
        (old["median"] / old.f5).quantile([0.05, 0.5]),
        (old.bias_inj < -0.05).sum(),
    )
    d = pd.read_parquet("private/pairs.parquet")
    d = d[(d.cls == "field") & d.W.between(13, 17.5)].copy()
    d["delta"] = d.mag1 - d.mag2
    b = (
        d.groupby(["eid1", "eid2"])
        .delta.agg(["median", "size"])
        .query("size>=8")
        .sort_values("median")
    )
    chosen = []
    for g in [b, b.iloc[::-1], b.loc[b["median"].abs().sort_values().index]]:
        nights = set()
        for i, j in g.index:
            n = l.at[i, "night_id"]
            if n not in nights:
                chosen.extend([i, j])
                nights.add(n)
            if len(nights) == 40:
                break
    jobs = pd.DataFrame(index=l.index)
    for c, e in [("target", a.eid), ("sampled", plan.eid), ("old", old.eid), ("pair", chosen)]:
        jobs[c] = jobs.index.isin(e)
    jobs = jobs[jobs.any(axis=1)].sample(frac=1, random_state=91)
    jobs.to_csv("tables/jobs.csv")
    print(jobs.sum(), len(jobs))
