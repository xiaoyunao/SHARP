"""Compare local and transferable interventions on identical common stars."""

from model import *
from precision import ci


def table():
    d = pd.read_parquet("private/comparisons.parquet")
    rows = []
    for tag, g in d.groupby("test"):
        for subset, b in [
            ("common", g.dropna(subset=["map", "local", "d6", "d10", "wide"])),
            ("all", g),
        ]:
            for key in [
                "native",
                "scalar",
                "growth",
                "large",
                "rawgrowth",
                "growth_fit",
                "local_large",
                "map",
                "local",
                "d6",
                "d10",
                "wide",
                "pixel",
            ]:
                h = b.dropna(subset=[key])
                h = h[h.groupby(["i", "j"]).star.transform("size") >= 8]
                if not len(h):
                    continue
                a = h.groupby(["i", "j"])[key].median().abs().rename("offset").reset_index()
                for j, c in enumerate("ij", 1):
                    a["n" + str(j)] = a[c].map(l.night_id)
                    a["f" + str(j)] = a[c].map(l.field_id)
                lo, hi = ci(a, "offset", np.median)
                v = h.drop_duplicates("star")[key]
                rows.append(
                    dict(
                        test=tag,
                        subset=subset,
                        term=key,
                        pairs=len(a),
                        fields=len(set(zip(a.f1, a.f2))),
                        nights=a.n1.nunique(),
                        stars=len(v),
                        shift=a.offset.median(),
                        lo=lo,
                        hi=hi,
                        p90=a.offset.quantile(0.9),
                        signed=v.median(),
                        width=scatter(v),
                        tail=(abs(v) > 0.15).mean(),
                    )
                )
    pd.DataFrame(rows).to_csv("tables/interventions.csv", index=False)
    # Quantify the explicitly missed cases, including bracket geometry
    r = pd.read_csv("tables/returns.csv").groupby("first").eid.agg(["first", "last"])
    r["night"] = r["first"].map(l.night_id)
    r["miss"] = r["first"].map(l.field_id) == r["last"].map(l.field_id)
    t = pd.read_csv("tables/dense.csv")
    t = t[t.N >= 8]
    a = t[t.test.isin(["near", "reverse", "control", "bracket"])].pivot(
        index="night", columns="test", values=["native", "map", "dt", "sampling", "N", "f", "g"]
    )
    a.columns = ["_".join(c) for c in a.columns]
    a = r.set_index("night").join(a)
    a.to_csv("tables/ordering.csv")
    print("return", len(r), r.miss.sum(), a[["native_near", "native_reverse"]].corr().iloc[0, 1])
    u = t[t.test == "near"]
    print(u[["native", "local", "sampling", "strict", "bright", "faint", "solar"]].abs().median())


if __name__ == "__main__":
    table()
