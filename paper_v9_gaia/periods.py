from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys, os
import pandas as pd, numpy as np
import sample

D = sample.D = Path("annual/period_analysis/annual_20261218").resolve()
import trials
from scipy.spatial import cKDTree


def cohorts(p):
    l = pd.read_csv(
        "base/ledger.csv.gz", usecols=["eid", "center_ra_deg", "center_dec_deg"]
    )
    p = p.merge(l, on="eid", validate="m:1").sort_values(["number", "utc"])
    p["center_group"] = -1
    for num, g in p.groupby("number"):
        ra, de = np.deg2rad(g[["center_ra_deg", "center_dec_deg"]].values.T)
        xyz = np.c_[np.cos(ra) * np.cos(de), np.sin(ra) * np.cos(de), np.sin(de)]
        tree = cKDTree(xyz)
        idx = np.full(len(g), -1)
        for i in range(len(g)):
            if idx[i] < 0:
                z = np.array(
                    tree.query_ball_point(xyz[i], 2 * np.sin(np.deg2rad(0.15)))
                )
                idx[z[idx[z] < 0]] = i
        p.loc[g.index, "center_group"] = idx
    ref = pd.read_csv(D / "census/all855.csv").set_index("number")
    rows = []
    visits = []
    for k, g in p.groupby("number"):
        long, count = sample.choose(g)
        c, _ = sample.choose(g.assign(field_id=g.center_group))
        x = ref.loc[k]
        rows.append(
            dict(
                number=k,
                previous=x.stable,
                ref_h=x.ref_h,
                LCDB_U=x.LCDB_U,
                source=x.ref_source,
                points=len(g),
                nights=g.night_id.nunique(),
                fields=g.field_id.nunique(),
                centers=g.center_group.nunique(),
                median_W=g.mag_aper4.median(),
                all_days=np.ptp(g.utc),
                single_days=g.groupby("field_id").utc.agg(np.ptp).max(),
                span_choice=long,
                count_choice=count,
                center_choice=c,
            )
        )
        if True:
            for n, h in g.groupby("night_id"):
                fields = h.field_id.nunique()
                centers = h.center_group.nunique()
                complete = h.start.notna().all()
                origin = "unassigned"
                if fields > 1:
                    origin = "adjacent_overlap" if centers > 1 else "shared_center"
                elif centers > 1:
                    origin = "offset"
                elif complete:
                    origin = (
                        "different_blocks" if h.cycle_id.nunique() > 1 else "same_block"
                    )
                visits.append(
                    dict(
                        number=k,
                        night=n,
                        points=len(h),
                        excess=max(0, len(h) - 3),
                        fields=fields,
                        centers=centers,
                        span_h=np.ptp(h.utc) * 24,
                        plan_rows=h.start.notna().sum(),
                        origin=origin,
                    )
                )
    s = pd.DataFrame(rows)
    v = pd.DataFrame(visits)
    return s, v


def jobs(p, s):
    for k, g in p.groupby("number"):
        yield "all", k, g
        h = g.groupby("night_id").head(3)
        if len(h) >= 40:
            yield "three", k, h
        h = g[g.field_id == s.at[k, "span_choice"]]
        if len(h):
            yield "span_choice", k, h[h.groupby("night_id").eid.transform("size") >= 3]


def main(tag):
    p = pd.read_parquet(f"private/{tag}_points.parquet")
    s, v = cohorts(p)
    rows = []
    with ProcessPoolExecutor(int(os.getenv("SLURM_CPUS_PER_TASK", 2))) as pool:
        for i, r in enumerate(pool.map(trials.process, jobs(p, s.set_index("number")))):
            rows.append(r)
            if i % 200 == 0:
                print(i)
    r = pd.DataFrame(rows)
    print(r.groupby("mode").selected.agg(["sum", "size"]))
    r.to_csv(f"tables/{tag}_fits.csv.gz", index=False)
    a = r[r["mode"] == "all"]
    s = s.merge(a[["number", "selected"]], validate="1:1")
    if tag == "before":
        assert (s.previous == s.selected).all() and s.selected.sum() == 86
    s.to_csv(f"tables/{tag}_cohorts.csv", index=False)
    v.merge(s[["number", "selected"]], validate="m:1").to_csv(
        f"tables/{tag}_visits.csv.gz", index=False
    )


if __name__ == "__main__":
    main(sys.argv[1])
