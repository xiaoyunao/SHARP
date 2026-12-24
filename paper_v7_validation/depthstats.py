from model import *
from imagecheck import delta


def crossing(q):
    z = q[q.level < 7].sort_values("level")
    return (
        np.interp(5, z.sn.values[::-1], delta[z.level.values][::-1])
        if z.sn.min() <= 5 <= z.sn.max()
        else np.nan
    )


def rates(a, wt=None):
    v = a.flux / a.sb
    err = (a.flux - a.truth) / a.s
    if wt is None:
        wt = np.ones(len(a))

    def quant(x):
        j = np.argsort(x)
        c = np.cumsum(wt[j])
        return np.interp(np.array([0.16, 0.5, 0.84]) * c[-1], c, np.asarray(x)[j])

    q = quant(v.values)
    z = quant(err.values)
    return dict(
        N=len(a),
        images=a.eid.nunique(),
        sn=2 * q[1] / (q[2] - q[0]),
        z68=(z[2] - z[0]) / 2,
        ztail=np.average(abs(err) > 3, weights=wt),
        bias=quant(((a.flux - a.truth) / a.f5).values)[1],
        abs_error=quant((abs(a.flux - a.truth) / a.f5).values)[1],
        detect=np.average(a.detect, weights=wt),
        median_det_bias=np.nanmedian((a.blind - a.truth) / a.f5),
    )


def tab(a):
    return pd.DataFrame(
        [
            dict(level=j, delta=delta[j] if j != 7 else np.nan, **rates(g))
            for j, g in a.groupby("level")
        ]
    )


def aggregate(files):
    sk = []
    inj = []
    for file in files:
        d = np.load(file)
        sk.append(d["sky"])
        inj.append(d["inj"])
    cols = ["eid", "ch", "x", "y", "mask", "N"] + [
        tag + "_" + c
        for tag in ["clip", "median", "masked", "robust", "mesh"]
        for c in ["med", "sb", "neg", "pos"]
    ]
    sky = pd.DataFrame(np.vstack(sk), columns=cols).astype(
        {"eid": int, "ch": int, "mask": int, "N": int}
    )
    a = pd.DataFrame(
        np.vstack(inj),
        columns="eid ch x y level input18 frac eta sb flux clip detect blind train hold real_frac".split(),
    ).astype({"eid": int, "ch": int, "level": int})
    a["truth"] = a.input18 * a.frac
    a["s"] = np.sqrt(a.sb**2 + a.truth * a.eta / a.eid.map(l.gain))
    a["f5"] = 5 * a.sb
    a["night"] = a.eid.map(l.night_id)
    a["bank"] = a.ch.gt(8).astype(int)
    a["edge"] = np.maximum(abs(a.x / 4608 - 1), abs(a.y / 4616 - 1)) > 0.8
    for key in ["sky", "seeing_arcsec", "zp", "detected"]:
        a[key] = pd.qcut(a.eid.map(l[key]), 4, labels=False)
    a.to_parquet("private/inj.parquet")
    sky.to_parquet("private/sky.parquet")


def qtile(y, w, p):
    j = np.argsort(y)
    c = np.cumsum(np.asarray(w)[j])
    return np.asarray(y)[j][np.searchsorted(c, np.asarray(p) * c[-1])]


def report():
    a = pd.read_parquet("private/inj.parquet").reset_index(drop=True)
    sky = pd.read_parquet("private/sky.parquet")
    assert not sky.duplicated(["eid", "ch", "mask"]).any()
    m = json.load(open("tables/model.json"))
    design = pd.read_csv("tables/design.csv").set_index("eid")
    curves = tab(a)
    base = crossing(curves)
    print(
        "curve",
        curves[["level", "N", "images", "sn", "z68", "bias", "detect"]]
        .round(4)
        .to_string(index=False),
        base,
    )
    rng = np.random.default_rng(7015)
    nights, ix = np.unique(a.night, return_inverse=True)
    # Crossings on independent image blocks, 100 draws
    boots = []
    for j in range(100):
        w = rng.exponential(size=len(nights))[ix]
        q = pd.DataFrame([dict(level=k, **rates(g, w[g.index])) for k, g in a.groupby("level")])
        boots.append([crossing(q), *q.sn])
    boots = np.array(boots)
    curves["lo"], curves["hi"] = np.quantile(boots[:, 1:], [0.025, 0.975], axis=0)
    curves.to_csv("tables/recovery.csv", index=False)
    rows = []
    for key in ["sky", "seeing_arcsec", "zp", "detected", "bank", "edge", "ch"]:
        for level, g in a.groupby(key):
            z = tab(g)
            b = z[z.level == 3].iloc[0]
            rows.append(
                dict(
                    by=key,
                    bin=level,
                    cross=crossing(z),
                    N=len(g),
                    bias=b.bias,
                    z68=b.z68,
                    sn=b.sn,
                    detect=b.detect,
                    false=z.iloc[-1].detect,
                    real_minus_psf=(g.real_frac - g.frac).median(),
                )
            )
    pd.DataFrame(rows).to_csv("tables/recovery_strata.csv", index=False)
    bias = []
    for k, g in sky.groupby("mask"):
        for tag in ["clip", "median", "masked", "robust", "mesh"]:
            w = g[g.N >= 30]
            y = w[tag + "_med"] / w[tag + "_sb"] / 5
            by = y.groupby(w.eid).median()
            bias.append(
                dict(
                    mask=k,
                    sky=tag,
                    positions=g.N.sum(),
                    channels=len(w),
                    images=len(by),
                    signed=by.median(),
                    p05=by.quantile(0.05),
                    frac_negative=(by < 0).mean(),
                    width=w[tag + "_sb"].median(),
                    wings=(w[tag + "_pos"] / w[tag + "_neg"]).median(),
                )
            )
    pd.DataFrame(bias).to_csv("tables/bias.csv", index=False)
    sky.to_csv("tables/blank.csv.gz", index=False, float_format="%.7g")
    g = a.groupby(["eid", "ch"])[["frac", "eta", "real_frac", "train", "hold"]].median()
    h = sky[sky["mask"] == 2].join(g, on=["eid", "ch"])
    h["correction"] = -predict(h.x + 0.5, h.y + 0.5, m, "smoothnative")
    h["gain"] = h.eid.map(l.gain)
    K = 25 * h.eta / h.gain
    h["F5"] = (K + np.sqrt(K**2 + 100 * h.robust_sb**2)) / 2
    h["old_style"] = h.eid.map(l.zp) + h.eid.map(l.c8) - 2.5 * np.log10(5 * h.clip_sb)
    h["native"] = h.eid.map(l.zp) + h.eid.map(l.c8) - 2.5 * np.log10(h.F5) + base
    h["corrected"] = h.native + h.correction
    h["reference"] = h.eid.map(l.zp) - 2.5 * np.log10(h.F5 / h.frac) + base
    h["valid"] = (h.N >= 30) & np.isfinite(h.native)
    h.to_csv("tables/channels.csv.gz", index=False, float_format="%.8g")
    vals = []
    for i, q in h[h.valid].groupby("eid"):
        vals.append(
            dict(
                eid=i,
                channels=len(q),
                blank=q.N.sum(),
                accepted=qtile(q.native, q.N, 0.5),
                **{k: q[k].median() for k in ["native", "corrected", "reference"]},
            )
        )
    f = design.join(pd.DataFrame(vals).set_index("eid"))
    f["status"] = np.select(
        [f.channels.isna(), f.channels < 12],
        ["insufficient_PSF_or_blank", "low_coverage"],
        "usable",
    )
    f.to_csv("tables/depth_frames.csv")
    ans = []
    for tag, z in [
        ("area", f[f.channels >= 12]),
        ("full", f[f.channels == 16]),
        ("any", f.dropna(subset=["channels"])),
        ("one", f[(f.channels >= 12) & (f.quartile == 0)]),
        ("two", f[(f.channels >= 12) & (f.quartile < 2)]),
    ]:
        if len(z) == 0:
            continue
        for key in ["native", "corrected", "reference", "accepted"]:
            for weight in ["exposure", "night"]:
                w = (
                    z.weight
                    if weight == "exposure"
                    else z.weight / z.groupby("night").weight.transform("sum")
                )
                n, idx = np.unique(z.night, return_inverse=True)

                def quant(w, p):
                    return qtile(z[key].values, w, p)

                # Night resampling plus visit-level multipliers and independent crossing uncertainty
                b = np.array(
                    [
                        quant(
                            w.values
                            * np.bincount(rng.integers(len(n), size=len(n)), minlength=len(n))[
                                idx
                            ]
                            * rng.exponential(size=len(z)),
                            0.5,
                        )
                        + rng.choice(boots[:, 0])
                        - base
                        for _ in range(800)
                    ]
                )
                ans.append(
                    dict(
                        method=tag,
                        scale=key,
                        weights=weight,
                        N=len(z),
                        nights=len(n),
                        **dict(
                            zip(
                                ["p16", "q1", "median", "q3", "p84"],
                                quant(w, [0.16, 0.25, 0.5, 0.75, 0.84]),
                            )
                        ),
                        lo=np.nanpercentile(b, 2.5),
                        hi=np.nanpercentile(b, 97.5),
                        within=z.groupby("night")[key].std().median(),
                        between=scatter(z.groupby("night")[key].median()),
                        cross=base,
                        cross_lo=np.nanpercentile(boots[:, 0], 2.5),
                        cross_hi=np.nanpercentile(boots[:, 0], 97.5),
                    )
                )
    print(pd.DataFrame(ans).head(6).round(4).to_string(index=False))
    pd.DataFrame(ans).to_csv("tables/limits.csv", index=False)
    old = pd.read_csv("base/apertures.csv").set_index("eid")
    t = old.join(
        sky.query("mask==2").groupby("eid")[["N", "robust_med", "robust_sb"]].median(),
        rsuffix="_new",
    )
    t["old_signed"] = t["median"] / t.f5
    t["deep_signed"] = t.robust_med / (5 * t.robust_sb)
    t[["night_id", "n", "channels", "limit", "old_signed", "deep_signed", "N"]].to_csv(
        "tables/old_depth.csv"
    )
    assert len(old) == 168 and old.n.sum() == 810323 and sum(old["median"] < 0) == 167
    for key, wt in [
        ("exposure", old.night_id.map(l.groupby("night_id").size())),
        ("night", np.ones(len(old))),
    ]:
        print("old", key, qtile(old.limit, wt, [0.25, 0.5, 0.75]))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        aggregate(sorted(Path("private/image").glob("*.npz")))
    report()
