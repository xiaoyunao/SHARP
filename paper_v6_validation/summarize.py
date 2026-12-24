from sample import *
import json, sys


def ghosts(o):
    a = pd.read_csv("private/window.csv.gz", dtype={"object": str})
    ps = pd.read_csv("private/profile.csv")
    a = a.merge(ps, how="left", validate="1:1")
    q = a[a.kind == "control"]
    arch = a[a.kind == "archive"]
    assert len(arch) == 5745 and arch.linked.all()
    g = arch[arch.status == "likely"]
    assert len(g) == 22 and len(q) == 29770
    a["stage"] = np.select(
        [
            a.width.eq("abnormal"),
            a.width.ne("normal"),
            a.psf.eq("abnormal"),
            a.psf.ne("normal"),
            a.status.eq("likely"),
            a.status.eq("no_signature"),
        ],
        ["width", "unknown_width", "psf", "unknown_psf", "pointing", "pass"],
        "inconclusive",
    )
    a[a.psf.notna()].drop(columns="object").to_csv(o / "profiles.csv", index=False)
    a.groupby(["kind", "linked", "status"]).size().reset_index(name="n").to_csv(
        o / "pointing.csv", index=False
    )
    a[a.psf.notna()].groupby(["kind", "width", "psf", "stage"]).size().reset_index(
        name="N"
    ).to_csv(o / "intersection.csv", index=False)
    rows = []
    for tag, d in [
        ("standard", q),
        ("linked", q[q.linked]),
        ("profile", q[q.width.notna()]),
    ]:
        for cut, z in [
            ("all", d),
            ("supplement", (d[(d.extra >= 5) & (d.span_px >= 5)])),
            ("time", d[(d.extra >= 5) & (d.span_px >= 5) & (d.extra_span_min >= 5)]),
        ]:
            rows.append(
                dict(
                    scope=tag,
                    cut=cut,
                    windows=len(z),
                    objects=z.object.nunique(),
                    nights=z.night.nunique(),
                    object_nights=len(z.drop_duplicates(["object", "night"])),
                    possible=sum(z.status == "possible"),
                    likely=sum(z.status == "likely"),
                    insufficient=sum(
                        ~z.status.isin(["possible", "likely", "no_signature"])
                    ),
                )
            )
    pd.DataFrame(rows).to_csv(o / "control.csv", index=False)


def depth(o):
    l = pd.read_csv("private/schedule.csv")
    m = pd.read_csv("private/meta.csv")
    m["closure"] = m.raw_identity + m.zp + m.c8 - 22.5
    m = m.drop(columns="raw_identity")
    b = pd.DataFrame(
        [
            json.loads(f.read_text())
            for f in sorted(Path("private/blank").glob("*.json"))
        ]
    )
    b.loc[b.status != "ok", "status"] = b.status.str.split().str[0]
    b = b.merge(l[["eid", "night_id", "seeing_arcsec", "sky_adu"]], validate="1:1")
    b.to_csv(o / "apertures.csv", index=False)
    a = l.merge(m, on="eid", how="left", validate="1:1")
    a["stellar"] = np.select(
        [a.detected.isna(), a.thinned.eq(0)], ["outside_snapshot", "empty"], "read"
    )
    a = a.merge(b[["eid", "status", "limit", "n"]], how="left", validate="1:1")
    a["status"] = a.status.fillna("outside_depth_sample")
    a.drop(columns=["limiting_mag"]).to_csv(
        o / "ledger.csv.gz", index=False, float_format="%.12g"
    )
    assert len(a) == 53398 and a.night_id.nunique() == 168
    p = pd.read_csv("private/parent.csv")
    p.groupby("W")[["parent", "usable"]].sum().assign(
        fraction=lambda x: x.usable / x.parent
    ).to_csv(o / "parent.csv")
    c = pd.read_csv("private/cal.csv")
    c.groupby("eid")[["N", "dz", "dc", "shift_mag"]].median().to_csv(
        o / "calibration.csv.gz"
    )
    b = b[b.status.eq("ok") & b.limit.notna()]
    b = b.sort_values("limit")
    w = l.groupby("night_id").size() / b.groupby("night_id").size()
    rng = np.random.default_rng(7188)
    rows = []
    for tag, wt in [
        ("frame", np.ones(len(b))),
        ("night_expansion", b.night_id.map(w).values),
    ]:

        def quant(x, probs):
            return b.limit.values[
                np.searchsorted(np.cumsum(x), np.array(probs) * sum(x))
            ]

        labels, ix = np.unique(b.night_id, return_inverse=True)
        draws = [
            quant(
                wt
                * np.bincount(
                    rng.integers(len(labels), size=len(labels)), minlength=len(labels)
                )[ix],
                0.5,
            )
            for _ in range(2000)
        ]
        rows.append(
            dict(
                method=tag,
                frames=len(b),
                nights=len(labels),
                **dict(
                    zip(
                        ["p16", "q1", "median", "q3", "p84"],
                        quant(wt, [0.16, 0.25, 0.50, 0.75, 0.84]),
                    )
                ),
                lo=np.percentile(draws, 2.5),
                hi=np.percentile(draws, 97.5)
            )
        )
    pd.DataFrame(rows).to_csv(o / "depth.csv", index=False)
    z = b.assign(
        half_ratio=b.half / b.width,
        wide=b.mask16 / b.width,
        skymed=b.sky_med / b.width,
        skew=b.positive / b.negative,
        shot_loss=b.no_shot - b.pooled,
    )
    z.select_dtypes("number").quantile([0.16, 0.5, 0.84]).T.to_csv(o / "checks.csv")


if __name__ == "__main__":
    o = Path(sys.argv[1])
    depth(o)
    ghosts(o)
