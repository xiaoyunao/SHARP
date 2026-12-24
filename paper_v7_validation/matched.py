"""A comparison of identical stars in adjacent fields and at the same pointing."""

import dense
from dense import *


def one(fields):
    fields = list(fields)

    def score(v):
        i, j, k, h = v
        a, b, c, d = (l.loc[r] for r in v)
        time = abs((a.mjd - b.mjd) - (c.mjd - d.mjd)) * 1440
        alt = max(
            abs(a.field_altitude_deg - c.field_altitude_deg),
            abs(b.field_altitude_deg - d.field_altitude_deg),
        )
        seeing = max(
            abs(a.seeing_arcsec - c.seeing_arcsec), abs(b.seeing_arcsec - d.seeing_arcsec)
        )
        sky = max(
            abs(np.log(max(a.sky, 1) / max(c.sky, 1))), abs(np.log(max(b.sky, 1) / max(d.sky, 1)))
        )
        return np.array([time, alt, seeing, sky])

    pairs = list(combinations(fields, 2))
    groups = {k: [] for k in [False, True]}
    for i, j in pairs:
        groups[l.at[i, "field_id"] == l.at[j, "field_id"]].append((i, j))
    combos = [(*a, *b) for a in groups[False] for b in groups[True]]
    # One shared endpoint where possible. Limit pair search before looking at any fluxes.
    combos = [v for v in combos if len(set(v)) == 3]
    scores = np.array([score(c) for c in combos])
    metric = np.linalg.norm(scores / [15, 3, 0.5, 0.25], axis=1)
    data = {i: calibrated(i) for i in fields}
    for r in np.argsort(metric):
        v = combos[r]
        a, b, c, d = [data[i] for i in v]
        sel = a.index.intersection(b.index).intersection(c.index).intersection(d.index)
        if len(sel) < 8:
            continue
        row = (
            dict(zip(["i", "j", "u", "v"], v))
            | dict(zip(["dt", "dalt", "dseeing", "dlogsky"], scores[r]))
            | dict(night=l.at[v[0], "night_id"], N=len(sel))
        )
        for key in ["native", "map", "local", "growth", "large"]:
            for label, x, y in [("same", c, d), ("cross", a, b)]:
                t = x.loc[sel, key] - y.loc[sel, key]
                row[label + "_" + key] = t.median()
                row[label + "_" + key + "_68"] = scatter(t)
                row[label + "_" + key + "_N"] = t.count()
        return row


if __name__ == "__main__":
    dense.M = json.load(open("tables/model.json"))
    rows = pd.read_csv("tables/returns.csv").groupby("first")
    with ProcessPoolExecutor(4) as pool:
        t = pd.DataFrame([u for u in pool.map(one, [q.eid.tolist() for _, q in rows]) if u])
    t.to_csv("tables/controls.csv", index=False)
    print(len(t), t.abs().median())
