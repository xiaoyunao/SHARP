"""Test inter-epoch master flat ratios and detector geometry on the raw subset."""

from collect import *
from model import scatter
from scipy.stats import spearmanr


def extract():
    rows = []
    for i in pd.read_csv("tables/stages.csv").eid.unique()[::2]:
        f = fits.getdata(root(i) / "CAL/flat.fits.gz", "IMG")
        for y in range(16):
            for x in range(16):
                v = f[y * 577 : (y + 1) * 577 : 4, x * 576 : (x + 1) * 576 : 4]
                rows.append(
                    dict(
                        night=l.at[i, "night_id"],
                        xbin=x,
                        ybin=y,
                        flat=np.nanmedian(v),
                        disp=scatter(v),
                    )
                )
    pd.DataFrame(rows).to_csv("tables/flats.csv", index=False)


def compare():
    a = pd.read_csv("tables/flats.csv")
    b = pd.read_csv("tables/detector.csv")
    a["norm"] = a.flat / a.groupby("night").flat.transform("median")
    a["contrast"] = 2.5 * np.log10(a.norm / a.groupby(["xbin", "ybin"]).norm.transform("median"))
    z = a.merge(b, on=["xbin", "ybin"])
    rows = []
    for n, q in z.groupby("night"):
        rows.append(
            dict(
                night=n,
                N=len(q),
                ratio68=scatter(q.contrast),
                range90=np.diff(q.contrast.quantile([0.05, 0.95]))[0],
                large68=scatter(q.large),
                growth68=scatter(q.growth),
                rho_ratio_large=spearmanr(q.large, q.contrast)[0],
                rho_sensitivity_large=spearmanr(q.large, q.norm)[0],
            )
        )
    pd.DataFrame(rows).to_csv("tables/flat_test.csv", index=False)


if __name__ == "__main__":
    if not Path("tables/flats.csv").exists():
        extract()
    compare()
