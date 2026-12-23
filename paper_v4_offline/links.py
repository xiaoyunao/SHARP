from blind import (
    ledger,
    block,
    root,
    Path,
    defaultdict,
    json,
    np,
    csv,
    gzip,
    os,
    Table,
    fits,
    Counter,
    ProcessPoolExecutor,
)
from heliolincrr.pointing_check import Night, HEADER, COLUMNS
import hashlib, pandas as pd

cache = Path(os.environ["A"]) / "cache"
known = defaultdict(dict)
sat = defaultdict(set)
for r in csv.DictReader(gzip.open("private/known.csv.gz", "rt")):
    known[r["night"]][r["member"]] = r["name"]
for r in csv.DictReader(open("private/moons.csv")):
    if r["confirmed"] == "True":
        sat[r["night"]].add(r["member"])


def process(n):
    d = json.loads(Path("blind", n + ".json").read_text())
    ks = {k for _, k, _ in ledger[n]}
    assert len(ks) == 1
    k = ks.pop()
    mids = {f: t for t, _, f in ledger[n]}
    src = cache / (k + ".npz")
    frames = []
    meta = []
    obs = []
    if src.exists():
        with np.load(src) as a:
            frames = list(a["frames"])
            meta = list(a["meta"])
            obs = [a["obs"]]
    for p in sorted((Path("restored") / k).glob("*.gz")):
        if p.name in frames and np.any(obs[0][:, 0] == frames.index(p.name)):
            continue
        with fits.open(p) as h:
            v = h[1].data
            obs.append(
                np.column_stack(
                    [np.full(len(v), len(frames))] + [v[c] for c in COLUMNS]
                )
            )
            frames.append(p.name)
            meta.append([h[1].header.get(c, np.nan) for c in HEADER])
    if not frames:
        assert not d["members"]
        return [], [], []
    obs = np.vstack(obs)
    for f in frames:
        if block[k, f]:
            obs = obs[
                (obs[:, 0] != frames.index(f)) | ~np.isin(obs[:, 1], list(block[k, f]))
            ]
    model = Night(frames, np.asarray(meta), obs)
    std = Night(
        frames,
        np.asarray(meta),
        obs[np.isin(obs[:, 0], [i for i, f in enumerate(frames) if f in mids])],
    )
    keys = {
        j
        for chain in d["members"]
        if not any(x in known[k] or x in sat[n] for x in chain)
        for j in chain
    }
    needed = defaultdict(set)
    for key in keys:
        f, i = key.split(":")
        needed[f].add(int(i))
    points = {}
    ordered = obs[np.argsort(obs[:, 0])]
    for j in np.unique(obs[:, 0]).astype(int):
        f = frames[j]
        if f not in needed:
            continue
        lo, hi = np.searchsorted(ordered[:, 0], [j, j + 1])
        sub = ordered[lo:hi]
        for row in sub[np.isin(sub[:, 1], list(needed[f]))]:
            points[f + ":" + str(int(row[1]))] = row[1:]
    records = []
    candidate = []
    ctrl = []
    for q in d["members"]:
        h = hashlib.sha256((k + "|" + "|".join(sorted(q))).encode()).hexdigest()
        stars = [known[k].get(x) for x in q]
        hit = any(stars)
        moon = any(x in sat[n] for x in q)
        r = dict(night=n, member_hash=h, nobs=len(q), asteroid=hit, moon=moon)
        if hit and len(set(stars)) == 1:
            ctrl.append((k, stars[0]))
        if not hit and not moon:
            if all(x in points for x in q):
                fs = [x.split(":")[0] for x in q]
                v = np.array([points[x] for x in q])
                r["parallel"] = model.evaluate(fs, v)["status"]
                r["standard_only"] = std.evaluate(fs, v)["status"]
                candidate.append(
                    (h, k, [[mids[f], a[3], a[4], f, int(a[0])] for f, a in zip(fs, v)])
                )
            else:
                r["parallel"] = "missing_positions"
        records.append(r)
    return records, candidate, ctrl


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        records, candidates, ctrl = zip(*pool.map(process, sorted(ledger)))
    df = pd.DataFrame(sum(records, []))
    df.to_csv("private/paths.csv.gz", index=False)
    print(len(df), df.parallel.value_counts(), df.asteroid.sum(), df.moon.sum())
    Path("private/arcs.json").write_text(json.dumps(sum(candidates, [])))
    pd.DataFrame(sum(ctrl, []), columns=["night", "object"]).drop_duplicates().to_csv(
        "private/linked.csv", index=False
    )
    pd.DataFrame(
        [
            json.loads(p.read_text())["stats"]
            for p in sorted(Path("blind").glob("*.json"))
        ]
    ).fillna(0).to_csv("private/stats.csv", index=False)
