from period import *


def main():
    p = pd.read_parquet("private/corrected.parquet")
    u = p.groupby("number").supported.all()
    print("supported", sum(u), len(u))
    jobs = [(k, d, m, k in ids) for k, d in p.groupby("number") if u.loc[k] for m in ["E", "F"]]
    run(jobs, "rerun")
    assert u.loc[ids].all()
    p["fallback"] = p.local.isna()
    p["local"] = p.local.fillna(p.correction)
    run(
        [
            (k, d, m, True)
            for k, d in p[p.number.isin(ids)].groupby("number")
            for m in ["local", "ap3", "ap5", "psf", "fixed"]
            if (
                m not in ["local", "psf", "fixed"]
                or d[{"local": "local", "psf": "psf", "fixed": "fixed_sky"}[m]].notna().all()
            )
        ],
        "diagnostic",
    )
    b = pd.read_csv("base/fits.csv.gz")
    new = pd.read_csv("tables/rerun.csv")
    locked = pd.read_csv("base/cohorts.csv").set_index("number")
    tab = locked[["ref_h", "source", "stable", "points", "fields", "nights"]].copy()
    tab["supported"] = u
    for m, r in [
        ("A", b[b["mode"] == "all"]),
        ("C", b[b["mode"] == "empirical"]),
        ("E", new[new["mode"] == "E"]),
        ("F", new[new["mode"] == "F"]),
    ]:
        r = r.set_index("number")
        h = tab.ref_h
        tab[m] = r.selected
        tab[m + "_h"] = r.P_h
        tab[m + "_sigma"] = r.sigma_h
        f = 24 / tab[m + "_h"]
        tab[m + "_change_T"] = abs(f - 24 / tab.A_h) * r.span_d
        a = np.min([abs(f - j * 24 / h - k) for k in [1, -1] for j in [0.5, 1, 2]], axis=0)
        tab[m + "_result"] = np.select(
            [
                tab[m].isna(),
                ~tab[m].eq(True),
                h.isna(),
                abs(tab[m + "_h"] / h - 1) <= 0.01,
                abs(2 * tab[m + "_h"] / h - 1) <= 0.01,
                a * r.span_d < 0.5,
            ],
            ["unsupported", "rejected", "unknown", "direct", "double", "daily"],
            "other",
        )
    tab.to_csv("tables/transitions.csv")
    print(tab[tab.supported].filter(regex="result").apply(pd.Series.value_counts))


if __name__ == "__main__":
    main()
