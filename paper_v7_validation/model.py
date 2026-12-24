"""Correct only private L2 copies. Coordinates are FITS one-based."""

from prep import *
from scipy.spatial import cKDTree
import os, sys, time, json
from concurrent.futures import ProcessPoolExecutor


def scatter(x):
    return (np.diff(np.nanpercentile(x, [16, 84])) / 2).item() if len(x) > 4 else np.nan


from response_map import amp, basis, predict


def fold(star):
    return (pd.util.hash_pandas_object(star, index=False).values % 1000003) % 5


def get(i):
    f = Path(f"private/anchors/{i}.parquet")
    a = pd.read_parquet(f if f.exists() else Path("extra") / f)
    a = a[
        (a.dx < 1)
        & (a.amp < 0.08)
        & (a.W.between(13, 18.6))
        & (a.e4 < 0.15)
        & (a.e9 < 0.3)
        & a.m9.between(10, 23)
    ].copy()
    a["fold"] = fold(a.star)
    a["ch"] = amp(a.x, a.y) + 1
    a["growth"] = a.m4 - a.m9
    a["large"] = a.m9 - a.W
    a["native"] = a.m4 - a.W
    a["pixel"] = 2.5 * np.log10(a.area / 1.334)
    return a


def train(a):
    return a[
        (a.fold < 2) & a.W.between(13, 16.5) & (a.e4 < 0.06) & (a.near > 18) & (a.ann > 0.7)
    ].copy()


def robust(X, Y):
    ok = np.isfinite(Y)
    for i in range(4):
        coef, _, rank, s = np.linalg.lstsq(X[ok], Y[ok], rcond=1e-8)
        r = Y - X @ coef
        ok = np.abs(r) < max(3 * scatter(r[ok]), 0.015)
    return coef, rank, s[0] / s[-1]


def evaluate(i):
    path = Path(f"private/coeff/{i}.npz")
    if path.exists():
        return
    a = get(i)
    t = train(a)
    if len(t) < 70 or t.ch.nunique() < 13:
        np.savez(path, n=len(t))
        return
    data = {"n": len(t)}
    for name, steps in [("smooth", False), ("steps", True)]:
        Z = basis(t.x, t.y, steps)
        X = np.column_stack([np.ones(len(t)), t.color - 1.1, Z])
        for key in ["native", "growth", "large", "pixel"]:
            c, rank, cond = robust(X, t[key].values)
            data[name + key] = c
            data[name + "rank"] = rank
            data[name + "condition"] = cond
    np.savez(path, **data)


def local(t, x, y):
    ix = cKDTree(np.c_[t.x, t.y])
    dist, j = ix.query(np.c_[x, y], min(len(t), 32))
    ok = dist < 1850

    def est(v):
        z = np.where(ok, v[j], np.nan)
        return np.nanmedian(z, axis=1), 1.253 * np.nanmedian(
            np.abs(z - np.nanmedian(z, axis=1)[:, None]), axis=1
        ) * 1.4826 / np.sqrt(np.maximum(1, ok.sum(1)))

    gr, eg = est(t.growth.values)
    lg, el = est(t.large.values)
    return gr, lg, np.hypot(eg, el), ok.sum(1)


def freeze():
    rows = []
    co = []
    for f in sorted(Path("private/coeff").glob("*.npz")):
        r = dict(np.load(f))
        i = int(f.stem)
        m = l.loc[i]
        use = (
            "smoothnative" in r
            and r["smoothrank"] == 11
            and r["stepsrank"] == 26
            and r["stepscondition"] < 150
        )
        rows.append(
            dict(
                eid=i,
                night=m.night_id,
                field=m.field_id,
                N=int(r["n"]),
                usable=use,
                rank=int(r.get("stepsrank", 0)),
                condition=float(r.get("stepscondition", np.nan)),
                train=bool(use and m.night_id % 5 and m.field_id % 5 and m.night_id < 20260901),
            )
        )
        if rows[-1]["train"]:
            co.append(r)
    plan = pd.DataFrame(rows)
    plan.to_csv("tables/folds.csv", index=False)
    keys = [s + t for s in ["smooth", "steps"] for t in ["native", "growth", "large", "pixel"]]
    model = {k: np.median([c[k][2:] for c in co], axis=0).tolist() for k in keys}
    Path("tables/model.json").write_text(json.dumps(model, indent=2))
    print("trained", len(co), "of", len(rows), "coefficients", model["smoothnative"])


if __name__ == "__main__":
    Path("private/coeff").mkdir(exist_ok=True)
    q = pd.read_csv("tables/jobs.csv")
    todo = set(q[q.sampled].eid)
    with ProcessPoolExecutor(5) as pool:
        while todo:
            ready = [
                i
                for i in todo
                if (f := Path(f"private/anchors/{i}.parquet")).exists()
                and f.stat().st_mtime < time.time() - 3
            ]
            if ready:
                list(pool.map(evaluate, ready))
                todo -= set(ready)
            if len(sys.argv) > 1:
                break
            if todo:
                time.sleep(30)
    freeze()
