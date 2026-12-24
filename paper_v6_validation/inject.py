import trials as tr
import numpy as np, pandas as pd, json


def simulations():
    r = np.random.default_rng(64426)
    a = pd.read_csv("private/cohorts.csv")
    c = json.load(open("private/model.json"))
    a["bin"] = pd.cut(a.ref_h, [0, 6, 12, 24, np.inf], labels=False).fillna(4)
    a["Wbin"] = pd.qcut(a.median_W, 2, labels=False)
    picks = a.groupby(["bin", "Wbin"]).sample(3, random_state=431)
    rec = []
    for _, k, g in tr.jobs("empirical"):
        if k not in picks.number.values:
            continue
        t = g.emit - g.emit.min()
        y = g.mag_aper4

        def common(keys):
            ix = pd.factorize(keys)[0]
            return r.normal(size=ix.max() + 1)[ix]

        noise = (
            r.normal(size=len(g)) * g.err
            + c["field"] * common(g.night_id * 10000 + g.field_id)
            + 0.05 * common(g.night_id)
        )
        phase = r.random() * 2 * np.pi
        for j, (lo, hi) in enumerate([(2.1, 6), (6, 12), (12, 24), (24, 60), (1, 1)]):
            P = np.exp(r.uniform(np.log(lo), np.log(hi)))
            h = t * 48 * np.pi / P + phase

            def wave(h, b):
                return np.sin(2 * h) + b * np.sin(h + 0.6) + 0.12 * np.cos(4 * h + 0.4)

            for amp in [0] if j == 4 else [0.15, 0.4, 0.75]:
                for b in [0] if j == 4 else [0, 0.35]:
                    d = g.copy()
                    d["mag_aper4"] = (
                        y.median()
                        + noise
                        + amp
                        * wave(h, b)
                        / np.ptp(wave(np.linspace(0, 2 * np.pi, 4096), b))
                    )
                    for col in ["Mag_Aper3", "Mag_Aper5"]:
                        d[col] = d.mag_aper4 + g[col] - y
                    tag = "sim" + str(len(rec))
                    rec.append(
                        dict(
                            mode=tag,
                            number=k,
                            spin=P if amp else np.nan,
                            period_bin=j,
                            amplitude=amp,
                            odd=b,
                            phase=phase,
                            mag=y.median(),
                            max_hours=g.groupby("night_id").utc.agg(np.ptp).max() * 24,
                            fields=g.field_id.nunique(),
                            reference_bin=picks.set_index("number").loc[k, "bin"],
                        )
                    )
                    yield tag, k, d
    pd.DataFrame(rec).to_csv("private/design.csv", index=False)


if __name__ == "__main__":
    tr.execute(simulations(), "sim")
