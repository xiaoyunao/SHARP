from anchors import *


def plan():
    sel = set(jobs.index)
    p = pd.read_parquet("private/pairs.parquet")
    p = p[(p.cls == "field") & p.W.between(13, 17.5)].copy()
    d = p.groupby(["eid1", "eid2"]).size().sort_values(ascending=False)
    seen = set()
    rows = []
    for (i, j), n in d.items():
        if n < 8:
            break
        a, b = l.loc[i], l.loc[j]
        if a.night_id in seen:
            continue
        g = l[(l.night_id == a.night_id) & l.field_id.isin([a.field_id, b.field_id])].sort_values(
            "mjd"
        )
        if (g.field_id != g.field_id.shift()).sum() < 3:
            continue
        seen.add(a.night_id)
        for k in g.index:
            rows.append((i, j, k, n))
        if len(seen) >= 36:
            break
    d = pd.DataFrame(rows, columns=["first", "second", "eid", "support"])
    d.to_csv("tables/returns.csv", index=False)
    print(len(seen), len(d))
    return sorted(set(d.eid) - sel)


def catalog(i):
    # Reuse identical L2 extraction without loading L1
    work(i, only_catalog=True)
    if not Path(f"private/chips/{i}.npz").exists():
        process(i)


if __name__ == "__main__":
    add = plan()
    if len(sys.argv) > 1:
        jobs = jobs.reindex(list(jobs.index) + add, fill_value=False)
        with ProcessPoolExecutor(3) as pool:
            list(pool.map(catalog, add))
