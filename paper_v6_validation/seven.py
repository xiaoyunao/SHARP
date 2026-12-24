import trials as tr, numpy as np, pandas as pd, sys, inspect
from pathlib import Path
from types import SimpleNamespace


def run(dest):
    q = pd.read_csv(dest / "fits.csv.gz")
    grid = []
    photo = []
    z = pd.read_csv("../paper_v4_offline/five_point_review.csv")
    for _, k, d in tr.jobs("frozen"):
        if k not in tr.five + [1514, 1557] or _ != "all":
            continue
        a = q[(q["mode"] == "all") & (q.number == k)].iloc[0]
        ns = dict(tr.refit.__dict__, diagnostic=grid)
        src = inspect.getsource(tr.refit.run).replace(
            "g=best.frequency",
            "g=best.frequency\n        diagnostic.append(dict(number=r.number,removed=label,cpd=g,h=24/g,delta_T=(g-f)*T))",
        )
        exec(src, ns)
        check = ns["run"]((a, d))
        assert check["loo_family"] == a.loo_family
        t = d.emit.to_numpy() - d.emit.min()
        n = d.night_id.to_numpy()
        e = d.err.to_numpy()
        for col in ["Mag_Aper3", "mag_aper4", "Mag_Aper5", "psf_on_aper4"]:
            if col.startswith("psf"):
                if k not in tr.five:
                    continue
                y = z.set_index("input_row").loc[d.input_row, col].to_numpy()
            else:
                y = d[col].to_numpy()
            for drop in [0, *np.unique(n)]:
                ix = (n != drop) & np.isfinite(y) & (y > 8) & (y < 24)

                def refit(p, order=2):
                    return tr.refit.refine(
                        t[ix],
                        y[ix],
                        e[ix],
                        n[ix],
                        24 / p,
                        (0.225 if order == 4 else 0.45) / np.ptp(t),
                        order,
                    )[0]

                h = refit(a.P_h)
                b = refit(a.alternative_h)
                l = refit(2 * a.P_h, 4)
                if h and b and l:
                    photo.append(
                        dict(
                            number=k,
                            series=col,
                            drop=drop,
                            n=sum(ix),
                            p=24 / h.frequency,
                            alt=24 / b.frequency,
                            gap=b.bic - h.bic,
                            short_minus_long=h.bic - l.bic,
                            scaled_short_minus_long=sum(ix) * np.log(h.chi2 / l.chi2)
                            - 4 * np.log(sum(ix)),
                            scaled_gap=sum(ix) * np.log(b.chi2 / h.chi2),
                        )
                    )
    pd.DataFrame(grid).to_csv(dest / "omissions.csv", index=False)
    pd.DataFrame(photo).to_csv(dest / "sensitivity.csv", index=False)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
