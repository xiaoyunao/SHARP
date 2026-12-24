"""Count stars actually missed by taking first and last, before any longest-pair deduplication."""

from model import *


def check(fields):
    q = pd.concat(
        [get(i)[["star", "W", "fold", "eid", "x", "y", "m4"]] for i in fields], ignore_index=True
    )
    q = q[(q.fold >= 3) & (q.W <= 17.5)]
    q["field"] = q.eid.map(l.field_id)
    q["time"] = q.eid.map(l.mjd)
    q = q.sort_values(["star", "time"])
    g = q.groupby("star").field
    a = g.agg(["nunique", "first", "last"])
    multi = a[a["nunique"] > 1]
    lost = multi[multi["first"] == multi["last"]]
    return dict(
        night=l.at[fields[0], "night_id"],
        visits=len(fields),
        stars=len(a),
        cross=len(multi),
        missed=len(lost),
        fraction=len(lost) / max(1, len(multi)),
    )


if __name__ == "__main__":
    r = pd.read_csv("tables/returns.csv")
    with ProcessPoolExecutor(5) as pool:
        b = pd.DataFrame(pool.map(check, [list(g.eid) for _, g in r.groupby("first")]))
    b.to_csv("tables/endpoints.csv", index=False)
    print(b.sum())
