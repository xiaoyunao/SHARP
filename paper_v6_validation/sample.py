import pandas as pd, numpy as np
from pathlib import Path

A = Path("../paper_revision_20261115")
D = A / "period_analysis/annual_20261218"
five = [80605, 104179, 159781, 190434, 194592]


def choose(g):
    g = g[g.groupby(["field_id", "night_id"]).eid.transform("size") >= 3]
    q = g.groupby("field_id").agg(
        N=("eid", "size"), days=("utc", np.ptp), nights=("night_id", "nunique")
    )
    q = q.query("N>=40 and nights>=4")
    if q.empty:
        return -1, -1
    return (
        q.sort_values(["days", "N"], ascending=False).index[0],
        q.sort_values(["N", "days"], ascending=False).index[0],
    )


def main():
    cols = "night file_name field_id sequence_id noon_night exposure_key mid_utc quality center_ra_deg center_dec_deg field_altitude_deg sky_adu seeing_arcsec limiting_mag".split() + [
        f"l2_corner_{i}_{c}" for i in range(1, 5) for c in ("ra", "dec")
    ]
    l = (
        pd.read_csv(A / "tables/exposure_ledger.csv.gz", usecols=cols, low_memory=False)
        .query("quality")
        .reset_index(drop=True)
    )
    assert len(l) == l.exposure_key.nunique() == 53398
    l["eid"] = l.index
    u = pd.to_datetime(l.mid_utc, format="ISO8601", utc=True)
    l["night_id"] = (u - pd.Timedelta("4h")).dt.strftime("%Y%m%d").astype(int)
    assert (
        (l.night_id == l.noon_night).all()
        and l.night_id.nunique() == 168
        and l.night_id.between(20251115, 20261114).all()
    )
    l["mjd"] = u.dt.as_unit("ns").astype("int64") / 86400e9 + 40587
    assert np.diff(np.sort(l.mjd)).min() * 86400 > 0.02
    b = pd.read_csv(A / "tables/adjacent_visit_intervals.csv.gz")
    l = l.merge(
        b[["noon_night", "file_name", "pointing_group"]],
        on=["noon_night", "file_name"],
        validate="1:1",
    )
    l["field_id"] = l.field_id.astype(int)
    plan = pd.read_csv("private/plans.csv.gz")
    plan["start"] = (
        pd.to_datetime(plan.start_utc, utc=True, format="mixed").dt.as_unit("ns").astype("int64")
        / 86400e9
        + 40587
    )
    plan["night_id"] = plan.night.astype(int)
    plan["field_id"] = (
        pd.to_numeric(plan.field_id, errors="coerce").fillna(-1).astype(int)
    )
    # Only unambiguous schedule links within two minutes
    l = pd.merge_asof(
        l.sort_values("mjd"),
        plan[
            ["start", "field_id", "night_id", "cycle_id", "repeat", "mode"]
        ].sort_values("start"),
        left_on="mjd",
        right_on="start",
        by=["field_id", "night_id"],
        direction="nearest",
        tolerance=120 / 86400,
    )
    l.loc[
        l.duplicated(["night_id", "start"], keep=False),
        ["cycle_id", "repeat", "mode", "start"],
    ] = np.nan
    l = l.sort_values("eid")
    l.drop(columns=["exposure_key"]).to_csv("private/exposures.csv", index=False)
    l[
        ["night", "file_name", "noon_night", "mjd", "center_ra_deg", "center_dec_deg"]
    ].to_csv("private/ledger.csv", index=False)
    p = pd.read_parquet(D / "points.parquet")
    m = pd.read_parquet(
        A / "inputs/known_matched.parquet",
        columns=["night", "source_file", "asteroid_number"],
    ).iloc[p.input_row]
    assert (m.asteroid_number.values == p.key.values).all()
    p["file_name"] = m.source_file.str.replace(
        "_cat.fits.gz", ".fits", regex=False
    ).values
    p["night"] = m.night.astype(int).values
    p["number"] = p.key.astype(int)
    p = p.merge(l, on=["night", "file_name", "night_id"], validate="m:1")
    assert (
        (p.utc - p.mjd).abs().max() * 86400 < 0.01
        and len(p) == 52271
        and not p.duplicated(["number", "eid"]).any()
    )
    p = p.sort_values(["number", "utc"])
    p["center_group"] = -1
    from scipy.spatial import cKDTree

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
        long, count = choose(g)
        c, _ = choose(g.assign(field_id=g.center_group))
        x = ref.loc[k]
        rows.append(
            dict(
                number=k,
                stable=x.stable,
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
        if x.stable:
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
    s.to_csv("private/cohorts.csv", index=False)
    v.to_csv("private/visits.csv", index=False)
    p.to_parquet("private/sample.parquet")
    print(
        len(p),
        len(s),
        s[["single_days", "all_days"]].median(),
        (s.span_choice >= 0).sum(),
        (s.center_choice >= 0).sum(),
        s.stable.sum(),
        len(v),
        v.query("points>3").origin.value_counts(),
        v.excess.sum(),
    )


if __name__ == "__main__":
    main()
