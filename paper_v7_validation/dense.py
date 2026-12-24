"""Independent dense overlap controls and detector profile tests."""

from model import *
from itertools import combinations
from functools import lru_cache
import warnings

warnings.filterwarnings("ignore", category=RuntimeWarning)


def plans():
    rows = []

    def add(tag, i, j, h=-1):
        assert l.at[i, "mjd"] < l.at[j, "mjd"]
        rows.append((tag, i, j, h))

    for _, b in pd.read_csv("tables/returns.csv").groupby("first"):
        pairs = list(combinations(b.eid, 2))

        def dt(pair):
            return l.at[pair[1], "mjd"] - l.at[pair[0], "mjd"]

        def same(pair):
            return l.at[pair[1], "field_id"] == l.at[pair[0], "field_id"]

        cross = [a for a in pairs if not same(a)]
        i, j = min(cross, key=dt)
        add("near", i, j)
        add("control", *min(filter(same, pairs), key=lambda a: abs(dt(a) - dt((i, j)))))
        add(
            "reverse",
            *min([a for a in cross if l.at[a[0], "field_id"] != l.at[i, "field_id"]], key=dt),
        )
        i0, j0 = b.eid.iloc[[0, -1]]
        if not same((i0, j0)):
            add("endpoint", i0, j0)
        candidates = [
            (i, j, h) for i, j, h in combinations(b.eid, 3) if same((i, h)) and not same((i, j))
        ]
        add("bracket", *min(candidates, key=lambda a: dt(a[::2])))
    d = pd.read_parquet("private/epochs.parquet")
    for _, b in d[d.number.isin(ids)].groupby(["number", "night_id"]):
        if b.field_id.nunique() > 1:
            ps = [
                (i, j)
                for i, j in combinations(b.sort_values("utc").eid, 2)
                if l.at[i, "field_id"] != l.at[j, "field_id"]
            ]
            add("track", *min(ps, key=dt))
    z = pd.read_csv("tables/stages.csv")
    for _, b in z.groupby("pair"):
        add("raw", *sorted(b.eid.unique(), key=lambda i: l.at[i, "mjd"]))
    return rows


@lru_cache(5)
def calibrated(i):
    a = get(i)
    t = train(a)
    q = a[(a.fold >= 3) & (a.W <= 17.5)].copy()
    q["rawgrowth"] = q.growth - q.c4 + q.c9
    q["wide"] = np.where((q.e15 < 0.2) & (q.m15 < 24), q.m15 - q.W, np.nan)
    for k in [3, 5]:
        q["d" + str(2 * k)] = q["m" + str(k)] - q.W
    q["scalar"] = q.native - t.native.median()
    q["map"] = q.native - predict(q.x, q.y, M, "smoothnative")
    q["local"] = q["growth_fit"] = q["local_large"] = np.nan
    if len(t) >= 40:
        gr, lg, se, n = local(t, q.x, q.y)
        q["local"] = np.where(n >= 8, q.native - gr - lg, np.nan)
        q["growth_fit"] = np.where(n >= 8, q.native - gr, np.nan)
        q["local_large"] = np.where(n >= 8, q.native - lg, np.nan)
    return q.set_index("star")


terms = "native growth large rawgrowth wide d6 d10 scalar map local growth_fit local_large pixel".split()


def compare(args):
    tag, i, j, h = args
    A, B = calibrated(i), calibrated(j)
    common = A.index.intersection(B.index)
    if h > 0:
        common = common.intersection(calibrated(h).index)
    a, b = A.loc[common], B.loc[common]
    m, n = l.loc[i], l.loc[j]
    d = a[terms] - b[terms]
    if h > 0:
        alpha = (n.mjd - m.mjd) / (l.at[h, "mjd"] - m.mjd)
        d += alpha * (calibrated(h).loc[common, terms] - a[terms])
    if len(d):
        assert np.max(abs(d.growth + d.large - d.native)) < 1e-5
    strict = (a.e4 < 0.04) & (b.e4 < 0.04) & (a.amp < 0.025) & (np.minimum(a.near, b.near) > 20)
    diff = d.native[a.fold == 3].median() - d.native[a.fold == 4].median()
    row = dict(
        test=tag,
        i=i,
        j=j,
        h=h,
        night=m.night_id,
        f=m.field_id,
        g=n.field_id,
        dt=(n.mjd - m.mjd) * 1440,
        sky=m.sky - n.sky,
        fwhm=m.seeing_arcsec - n.seeing_arcsec,
        alt=m.field_altitude_deg - n.field_altitude_deg,
        N=len(a),
        strictN=strict.sum(),
        strict=d.native[strict].median(),
        solar=d.native[a.color.between(0.85, 1.1)].median(),
        bright=d.native[a.W < 15.5].median(),
        faint=d.native[a.W >= 15.5].median(),
        sampling=diff / 2,
        nlocal=d.local.count(),
    )
    for c in ["x", "y", "ch", "seeing"]:
        for t, r in enumerate([a, b]):
            row[c + str(t + 1)] = r[c].median()
    for k in terms:
        row[k] = d[k].median()
        row[k + "_68"] = scatter(d[k])
    data = pd.concat(
        [a[["x", "y", "ch", "W", "fold"]], b[["x", "y", "ch"]].add_suffix("2"), d], axis=1
    )
    data["test"] = tag
    data["i"] = i
    data["j"] = j
    return row, data.reset_index()


def cells(i):
    a = get(i)
    t = train(a)
    q = a[(a.fold >= 3) & (a.W <= 16.5) & (a.e4 < 0.05) & (a.near > 18)].copy()
    if len(q) < 40 or len(t) < 40:
        return None
    q["after"] = q.native - predict(q.x, q.y, M, "smoothnative")
    q["rawgrowth"] = q.growth - q.c4 + q.c9
    q["d6"] = q.m3 - q.W
    q["d10"] = q.m5 - q.W
    q["wide"] = np.where(q.e15 < 0.15, q.m15 - q.W, np.nan)
    q["localFWHM"] = q.seeing - q.seeing.median()
    q["color0"] = q.color - 1.1
    q["step"] = q.native - predict(q.x, q.y, M, "stepsnative")
    q["large30"] = q.large - q.wide - q.c9 + q.c15
    keys = "native after growth rawgrowth large wide d6 d10 pixel localFWHM step large30".split()
    q[keys] -= q[keys].median()
    # Signed distance from nearest internal seam, in detector pixels
    q["dx0"] = q.x - 0.5 - 1152 * np.rint((q.x - 0.5) / 1152).clip(1, 7)
    q["dy0"] = q.y - 4616.5
    q["seam"] = np.where(abs(q.dy0) < abs(q.dx0), 8, np.rint((q.x - 0.5) / 1152).clip(1, 7))
    q["dist"] = np.where(q.seam == 8, q.dy0, q.dx0)
    q["xbin"] = (q.x // 576).astype(int)
    q["ybin"] = (q.y // 577).astype(int)
    meta = dict(
        eid=i,
        N=len(q),
        folds=q.fold.nunique(),
        sep90=q.sep.quantile(0.9),
        closure=q.closure.abs().quantile(0.95),
        error=q.eratio.median(),
        r_growth=q.growth.corr(q.localFWHM, method="spearman"),
        r_native=q.native.corr(q.localFWHM, method="spearman"),
        growth68=scatter(q.growth),
        large68=scatter(q.large),
        native68=scatter(q.native),
        after68=scatter(q.after),
        zp=t.native.median(),
        check=(q.m4 - q.W).median(),
        ntrain=len(t),
    )
    return meta, q[["eid", "star", "xbin", "ybin", "seam", "dist", "W", "color0"] + keys]


def summarize():
    b = pd.read_csv("tables/folds.csv")
    test = b[~b.train].eid
    with ProcessPoolExecutor(6) as pool:
        z = [r for r in pool.map(cells, test, chunksize=6) if r]
    df = pd.DataFrame([r[0] for r in z])
    df.to_csv("tables/held_frames.csv", index=False)
    q = pd.concat([r[1] for r in z], ignore_index=True)
    print("disjoint frames", len(z), "unique stars", q.star.nunique())
    keys = list(q.columns[8:])

    def summary(q, groups, tag):
        g = q.groupby(groups, observed=True)
        a = g[keys].median()
        a["N"] = g.size()
        a["images"] = g.eid.nunique()
        a["stars"] = g.star.nunique()
        a.to_csv("tables/" + tag + ".csv", float_format="%.7g")

    summary(q, ["xbin", "ybin"], "detector")
    summary(q[q.dist.abs() < 120], ["seam", np.floor(q.dist / 20).rename("bin")], "seams")
    summary(
        q, ["xbin", "ybin", np.floor(q.W).rename("Wbin"), (q.color0 > 0).rename("red")], "strata"
    )
    q.to_parquet("private/maps.parquet")


if __name__ == "__main__":
    M = json.load(open("tables/model.json"))
    jobs = plans()
    if len(sys.argv) > 1:
        jobs = [
            x
            for x in jobs
            if all(
                (
                    Path(f"private/anchors/{i}.parquet").exists()
                    or Path(f"extra/private/anchors/{i}.parquet").exists()
                )
                for i in x[1:]
                if i > 0
            )
        ]
    with ProcessPoolExecutor(5) as pool:
        r, d = zip(*pool.map(compare, jobs, chunksize=5))
    a = pd.DataFrame(r)
    a.to_csv("tables/dense.csv", index=False)
    df = pd.concat(d)
    df.to_parquet("private/comparisons.parquet")
    z = a[a.N >= 8]
    print(z.groupby("test").size(), df.groupby("test").star.nunique())
    print(
        z.groupby("test")[terms + ["sampling"]]
        .agg(lambda a: a.abs().median())
        .round(4)
        .to_string()
    )
    summarize()
