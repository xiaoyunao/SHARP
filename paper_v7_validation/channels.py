"""Exposure-level support. No target data used for the stellar diagnostics."""

from model import *


def one(i):
    a = get(i)
    z = a[(a.fold >= 3) & (a.e4 < 0.06) & (a.W < 16.8)].copy()
    z["after"] = z.native - predict(z.x, z.y, M, "smoothnative")
    g = (
        z.groupby("ch")
        .agg(
            stars=("star", "size"),
            large=("large", "median"),
            growth=("growth", "median"),
            native=("native", "median"),
            after=("after", "median"),
        )
        .reindex(range(1, 17))
    )
    g["eid"] = i
    g["night"] = l.at[i, "night_id"]
    g["stars"] = g.stars.fillna(0)
    g["relative"] = g.stars / max(g.stars.median(), 1.0)
    c = np.load(f"private/chips/{i}.npz")
    if "image" in c:
        u = c["image"]
        b = c["mask"]
        g["flags"] = b.mean((1, 2))
        g["negative"] = (u < 0).mean((1, 2))
        g["counts"] = np.nanmedian(u, (1, 2))
    return g.reset_index()


if __name__ == "__main__":
    M = json.load(open("tables/model.json"))
    jobs = pd.read_csv("tables/jobs.csv")
    with ProcessPoolExecutor(6) as pool:
        a = pd.concat(pool.map(one, jobs.eid), ignore_index=True)
    a.to_csv("tables/support.csv.gz", index=False, float_format="%.6g")
    b = a.groupby(["night", "ch"]).median(numeric_only=True).reset_index()
    p = pd.read_parquet("private/epochs.parquet")
    p["ch"] = amp(p.x_win_px, p.y_win_px) + 1
    rows = []
    for (night, ch), z in p.groupby(["night_id", "ch"]):
        q = b[(b.night == night) & (b.ch == ch)].iloc[0]
        rows.append(
            dict(
                night=night,
                ch=ch,
                points=len(z),
                objects=z.number.nunique(),
                seven=sum(z.number.isin(ids)),
                stars=q.stars,
                relative=q.relative,
                flags=q["flags"],
                negative=q.negative,
            )
        )
    pd.DataFrame(rows).to_csv("tables/channel_tracks.csv", index=False)
    print(b[b.relative < 0.05].groupby("ch").size())
