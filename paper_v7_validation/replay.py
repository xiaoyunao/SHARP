"""Stellar aperture replay and absolute PSF check independent of the historic extractor."""

from model import *
from scipy.ndimage import shift
from imagecheck import weights
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
import warnings

warnings.filterwarnings("ignore", category=RuntimeWarning)


def measure(i):
    a = get(i).set_index("ix")
    f = np.load(f"private/chips/{i}.npz")
    if "ix" not in f:
        return
    sel = np.flatnonzero(np.isin(f["ix"], a.index))
    if len(sel) < 10:
        return
    q = a.loc[f["ix"][sel]].copy()
    z = f["patch"][sel].astype(float)
    mask = f["bad"][sel]
    y, x = np.mgrid[-18:19, -18:19]
    r = np.hypot(x, y)
    good = (~mask[:, r <= 16].any(1)) & (q.e4 < 0.045) & (q.e9 < 0.075)
    q = q[good].copy()
    z = z[good]
    if len(z) < 10:
        return
    sx, sy = (v.values - np.rint(v.values) for v in (q.x, q.y))
    sky = np.median(z[:, (r >= 13) & (r < 18)], axis=1)
    z -= sky[:, None, None]
    q["local_sky"] = sky
    q["peak"] = np.max(z[:, r < 3], axis=1)
    for j in [3, 4, 5, 9, 15]:
        area = weights(sx, sy, j, j + 1)
        span = np.s_[:, 17 - j : 20 + j, 17 - j : 20 + j]
        f0 = (area * z[span]).sum((1, 2))
        q["L" + str(j)] = l.at[i, "zp"] - 2.5 * np.log10(f0) + q["c" + str(j)]
        q["check" + str(j)] = q["L" + str(j)] - q["m" + str(j)]
        if j == 4:
            q["sky_diff"] = (f0 - 10 ** (0.4 * (l.at[i, "zp"] + q.c4 - q.m4))) / area.sum((1, 2))
            q["f8"] = f0
        if j == 9:
            q["f18"] = f0
    q["RAW"] = q.L4 - q.L9 - q.c4 + q.c9
    q["rawL2"] = q.m4 - q.m9 - q.c4 + q.c9
    q["growth_rebuilt"] = q.L4 - q.L9
    q["psf"] = np.nan
    tr = np.flatnonzero((q.fold < 2) & (q.e4 < 0.03) & (q.peak < 40000))
    test = np.flatnonzero(q.fold >= 3)
    if len(tr) > 10:
        templ = np.stack([shift(z[j], (-sy[j], -sx[j]), order=3) / q.f18.iloc[j] for j in tr])
        X = np.c_[q.x, q.y]
        a = cKDTree(X[tr])
        for j in test:
            w = a.query(X[j], k=min(15, len(tr)))[1]
            template = np.median(templ[w], axis=0)
            template /= template[r < 9].sum()
            u = shift(template, (sy[j], sx[j]), order=3)[r <= 7]
            b = np.linalg.lstsq(np.c_[u, np.ones(len(u))], z[j, r <= 7], rcond=None)[0]
            q.iloc[j, q.columns.get_loc("psf")] = l.at[i, "zp"] - 2.5 * np.log10(b[0])
    q["P"] = q.psf - q.W
    q["S"] = q.L4 - q.W
    q["L"] = q.L9 - q.W
    q["P_L"] = q.psf - q.L9
    q["corr"] = q.S - predict(q.x, q.y, M, "smoothnative")
    for key in ["P", "S", "L", "growth_rebuilt", "corr", "large", "native", "growth"]:
        q[key] -= q[key].median()
    return q[q.fold >= 3]


def graph():
    df = pd.read_parquet("private/pairs.parquet")
    df = df[df.W.between(13, 17.5)]
    rows = []
    for key, a in [("all", df), ("field", df[df.cls == "field"])]:
        for mode in ["exposure", "field"]:
            I, J = [a["eid" + s] for s in "12"]
            if mode == "field":
                I, J = I.map(l.field_id), J.map(l.field_id)
            d = pd.DataFrame({"u": I, "v": J}).value_counts()
            for threshold in [1, 8]:
                u = d[d >= threshold].index.to_frame(index=False)
                nodes, ix = np.unique(u, return_inverse=True)
                i, j = ix.reshape(-1, 2).T
                z = coo_matrix((np.ones(len(i)), (i, j)), shape=(len(nodes), len(nodes)))
                n, t = connected_components(z, directed=False)
                rows.append(
                    dict(
                        sample=key,
                        unit=mode,
                        threshold=threshold,
                        nodes=len(nodes),
                        edges=len(i),
                        components=n,
                        largest=np.bincount(t).max(),
                        nullity=n,
                    )
                )
    pd.DataFrame(rows).to_csv("tables/components.csv", index=False)


def report():
    a = pd.read_parquet("private/replay.parquet")
    keys = [
        "check3",
        "check4",
        "check5",
        "check9",
        "check15",
        "RAW",
        "rawL2",
        "P_L",
        "sky_diff",
        "S",
        "L",
        "P",
        "growth_rebuilt",
        "corr",
        "native",
        "growth",
        "large",
    ]
    rows = []
    for key, v in [
        ("frame", a.eid),
        ("x", a.x // 576),
        ("y", a.y // 577),
        ("peak", pd.qcut(a.peak, 6)),
        ("sky", pd.qcut(a.local_sky, 6)),
    ]:
        for label, q in a.groupby(v, observed=True):
            r = dict(
                by=key,
                bin=label,
                stars=q.star.nunique(),
                N=len(q),
                psf=q.P.count(),
                seeing=q.seeing.median(),
            )
            for name in keys:
                r[name] = q[name].median()
                r[name + "_68"] = scatter(q[name])
            rows.append(r)
    pd.DataFrame(rows).to_csv("tables/replay.csv", index=False, float_format="%.7g")
    print(len(a), a.star.nunique(), a.eid.nunique(), a.P.count(), a[keys].median().to_dict())
    graph()


if __name__ == "__main__":
    M = json.load(open("tables/model.json"))
    w = pd.read_csv("tables/jobs.csv").query("pair or target")
    jobs = w.eid.tolist()
    if len(sys.argv) > 1:
        jobs = [i for i in jobs if Path(f"private/anchors/{i}.parquet").exists()][:30]
    with ProcessPoolExecutor(7) as pool:
        d = pd.concat(list(pool.map(measure, jobs)), ignore_index=True)
    d.to_parquet("private/replay.parquet")
    report()
