"""Flag sparse night/readout support separately from geometric map coverage."""

from period import *
from response_map import amp


def scope():
    p = pd.read_parquet("private/corrected.parquet")
    p["ch"] = amp(p.x_win_px, p.y_win_px) + 1
    q = pd.read_csv("tables/channel_tracks.csv").rename(columns={"night": "night_id"})
    p = p.merge(
        q[["night_id", "ch", "relative", "stars"]],
        on=["night_id", "ch"],
        validate="m:1",
        how="left",
    )
    p["strong"] = (p.relative >= 0.1) & (p.stars >= 8)
    assert len(p) == 52271
    eligible = p.groupby("number").strong.agg(["size", "sum", "all"])
    t = pd.read_csv("tables/transitions.csv").set_index("number")
    t["night_supported"] = eligible["all"]
    t["sparse_points"] = eligible["size"] - eligible["sum"]
    t["frequency_change"] = np.select(
        [
            t.F_change_T <= 0.3,
            abs(t.F_change_T - t.index.map(p.groupby("number").emit.agg(np.ptp))) < 0.5,
            np.minimum(abs(24 / t.A_h - 12 / t.F_h), abs(24 / t.A_h - 48 / t.F_h))
            * t.index.map(p.groupby("number").emit.agg(np.ptp))
            < 0.3,
        ],
        ["same", "daily", "harmonic"],
        "other",
    )
    t.to_csv("tables/transitions.csv")
    rows = []
    for sub, b in [
        ("geometric", t),
        ("strict", t[t.night_supported]),
        ("sparse", t[~t.night_supported]),
        ("baseline", t[t.A]),
        ("additions", t[~t.A & t.C]),
        ("losses", t[t.A & ~t.C]),
    ]:
        for key in "ACEF":
            r = b[key + "_result"]
            rows.append(
                dict(
                    population=sub,
                    model=key,
                    N=len(b),
                    selected=b[key].sum(),
                    matches=r.isin(["direct", "double"]).sum(),
                    unknown=(r == "unknown").sum(),
                    daily=(r == "daily").sum(),
                    other=(r == "other").sum(),
                    shifted=(b[key] & (b[key + "_change_T"] > 0.3)).sum(),
                )
            )
    print(pd.DataFrame(rows).head(8))
    pd.DataFrame(rows).to_csv("tables/cohort.csv", index=False)
    b = pd.read_csv("tables/epochs.csv")
    z = pd.read_csv("tables/support.csv.gz")
    e = b.merge(
        z[["eid", "ch", "relative", "stars"]], on=["eid", "ch"], how="left", validate="m:1"
    )
    e["per_frame_ok"] = (e.relative >= 0.1) & (e.stars >= 8)
    e["night_ok"] = e.input_row.map(p.set_index("input_row").strong)
    e["clean"] = (e.psf_bad == 0) & (e.nearest >= 10) & (e.psf_fit < 1.5)
    e["local_used"] = e.local.notna()
    u = pd.read_csv("tables/lightcurves.csv.gz")
    r = u[(u["mode"] == "F") & (u.peak == "best")]
    e = e.merge(
        r[["number", "eid", "residual", "phase"]],
        on=["number", "eid"],
        how="left",
        validate="1:1",
    )
    e.to_csv("tables/quality.csv", index=False)
    result = []
    for k, a in e.groupby("number"):
        for tag in ["per_frame_ok", "night_ok", "clean", "local_used"]:
            kept = a[a[tag]]
            if len(kept) == len(a):
                continue
            d, s = input_data(k, p[p.input_row.isin(kept.input_row)], "F")
            gls.configure(d, s)
            q = search.solve((k, d))
            args = (
                d.emit.values - d.emit.min(),
                d.mag_aper4.values,
                d.err.values,
                d.night_id.values,
            )
            result.append(
                dict(
                    number=k,
                    cut=tag,
                    N=len(d),
                    h=q["P_h"],
                    alt=q["alternative_h"],
                    gap=q["delta_bic_next"],
                    short_minus_long=gap(*args, k, np.ptp(args[0])),
                )
            )
    print(pd.DataFrame(result).round(4))
    pd.DataFrame(result).to_csv("tables/exclusions.csv", index=False)


if __name__ == "__main__":
    scope()
