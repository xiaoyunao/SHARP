"""Hold out exposure quartiles and assess the paired propagation of image recovery."""

from model import *
from depthstats import crossing, tab, qtile


def recovery():
    a = pd.read_parquet("private/inj.parquet")
    f = pd.read_csv("tables/depth_frames.csv").set_index("eid")
    m = json.load(open("tables/model.json"))
    a["C"] = -predict(a.x, a.y, m, "smoothnative")
    a["weight"] = a.eid.map(f.weight) / a.groupby(["eid", "level"])["level"].transform("size")
    a["quartile"] = a.eid.map(f.quartile)
    a["month"] = a.night // 100
    a["group"] = np.select([a.quartile == 0, a.quartile == 1], ["first", "second"], "later")
    a["corr_group"] = pd.qcut(a.C, 4, labels=False)
    rows = []
    for key in ["month", "group", "corr_group"]:
        for label, z in a.groupby(key):
            b = tab(z)
            c = crossing(b)
            for r in b.itertuples():
                g = z[z.level == r.level]
                scale = 10 ** (-0.4 * g.C)
                ratio = g.flux * scale / (g.sb * scale)
                q = ratio.quantile([0.16, 0.5, 0.84]).values
                w = qtile((g.flux / g.sb).values, g.weight, [0.16, 0.5, 0.84])
                rows.append(
                    dict(
                        by=key,
                        bin=label,
                        cross=c,
                        level=r.level,
                        N=r.N,
                        sn=r.sn,
                        after_sn=2 * q[1] / (q[2] - q[0]),
                        weighted=2 * w[1] / (w[2] - w[0]),
                        detect=r.detect,
                        med_error_F5=r.bias,
                        abs_error_F5=r.abs_error,
                        corr=g.C.median(),
                        adu=(g.flux - g.truth).median(),
                        gain_eta=g.eta.median(),
                    )
                )
    pd.DataFrame(rows).to_csv("tables/paired_recovery.csv", index=False)
    v = a[a.level == 3].copy()
    v["error"] = (v.flux - v.truth) / v.f5
    stats = (
        v.groupby("eid")
        .error.agg(["median", "size"])
        .rename(columns={"median": "signed_F5", "size": "injected"})
    )
    stats["absolute"] = stats.signed_F5.abs()
    print("frame error", stats.absolute.median())
    stats.to_csv("tables/flux_bias.csv")
    q = pd.read_csv("tables/channels.csv.gz").query("valid").copy()
    q = q.join(f[["weight", "quartile", "night", "channels"]], on="eid")
    q = q[q.channels >= 12]
    a = []
    for key in ["native", "corrected", "reference"]:
        for ch, b in [(0, q), *list(q.groupby("ch"))]:
            a.append(
                dict(
                    ch=ch,
                    scale=key,
                    nights=b.night.nunique(),
                    N=len(b),
                    **dict(
                        zip(
                            ["p16", "q1", "median", "q3", "p84"],
                            qtile(
                                b[key].values,
                                b.weight / b.channels,
                                [0.16, 0.25, 0.5, 0.75, 0.84],
                            ),
                        )
                    ),
                )
            )
    pd.DataFrame(a).to_csv("tables/area.csv", index=False)


if __name__ == "__main__":
    recovery()
