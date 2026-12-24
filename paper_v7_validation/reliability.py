"""Night block calibration uncertainty, transfer and position diagnostics."""

from model import *
from repeat import sample, apply
from astropy.time import Time
from astropy.coordinates import get_body, get_sun
from astropy.utils import iers

iers.conf.auto_download = False


def uncertainty(b, model):
    rng = np.random.default_rng(44804)
    nights, ix = np.unique(b.night, return_inverse=True)
    coeff = np.stack([np.load(f"private/coeff/{i}.npz")["smoothnative"][2:] for i in b.eid])
    draws = []
    for _ in range(500):
        w = np.bincount(rng.integers(len(nights), size=len(nights)), minlength=len(nights))
        draws.append(np.median(np.repeat(coeff, w[ix], axis=0), axis=0))
    V = np.cov(np.stack(draws).T)
    np.savetxt("tables/covariance.csv", V, delimiter=",")
    X, Y = np.meshgrid(288 + 576 * np.arange(16), 288.5 + 577 * np.arange(16))
    B = basis(X.ravel(), Y.ravel())
    p = pd.DataFrame(
        dict(
            x=X.ravel(),
            y=Y.ravel(),
            correction=-B @ model["smoothnative"],
            uncertainty=np.sqrt(np.sum((B @ V) * B, axis=1)),
        )
    )
    p.to_csv("tables/uncertainty.csv", index=False)
    print("map uncertainty", p.uncertainty.quantile([0.5, 0.95, 1]).values)


def transfer(jobs, m):
    # FWHM and month dependence on independent exposures
    z = pd.read_csv("tables/held_frames.csv").set_index("eid")
    z = z.join(
        l[
            [
                "night_id",
                "field_id",
                "seeing_arcsec",
                "sky",
                "field_altitude_deg",
                "mjd",
                "detected",
                "center_ra_deg",
                "center_dec_deg",
            ]
        ]
    )
    tm = Time(z.mjd.values, format="mjd")
    moon = get_body("moon", tm)
    z["moon_angle"] = np.rad2deg(
        np.arccos(
            np.clip(
                np.sin(moon.dec.rad) * np.sin(np.deg2rad(z.center_dec_deg))
                + np.cos(moon.dec.rad)
                * np.cos(np.deg2rad(z.center_dec_deg))
                * np.cos(moon.ra.rad - np.deg2rad(z.center_ra_deg)),
                -1,
                1,
            )
        )
    )
    z["moon_illum"] = (1 - np.cos(moon.separation(get_sun(tm)).rad)) / 2
    z["airmass"] = 1 / np.sin(np.deg2rad(z.field_altitude_deg))
    z["month"] = z.night_id // 100
    z["hour"] = (z.mjd * 24 + 8 + 12) % 24 - 12
    z["zero_difference"] = abs(z.zp - z.check)
    z.to_csv("tables/held_frames.csv")
    rows = []
    for k in [
        "month",
        "seeing_arcsec",
        "sky",
        "moon_angle",
        "moon_illum",
        "airmass",
        "hour",
        "detected",
    ]:
        for tag, b in z.groupby(
            z[k] if k == "month" else pd.qcut(z[k], 4, duplicates="drop"), observed=True
        ):
            out = dict(by=k, bin=str(tag), n=len(b), nights=b.night_id.nunique())
            for key in [
                "growth68",
                "large68",
                "native68",
                "after68",
                "r_growth",
                "r_native",
                "zero_difference",
            ]:
                out[key] = b[key].median()
            rows.append(out)
    pd.DataFrame(rows).to_csv("tables/conditions.csv", index=False)


def audit(m):
    a = apply(sample(), m)
    a = a[(a.split >= 3) & a.W.between(13, 17.5)]
    z = pd.read_csv("tables/noise.csv").iloc[0]
    a["pred"] = np.sqrt(z.scale**2 * a["var"] + 2 * z.floor**2 + 2 * z.field**2 * (a.f1 != a.f2))
    a["norm"] = a.after / a.pred
    a["ch1"] = amp(a.x1, a.y1)
    a["ch2"] = amp(a.x2, a.y2)
    a["wrong"] = (a.ch1 + 1 != a.channel1) | (a.ch2 + 1 != a.channel2)
    a["jump"] = a.ch1 != a.ch2
    a["displacement"] = np.hypot(a.x1 - a.x2, a.y1 - a.y2)
    rows = []
    for kind, b in a.groupby("cls"):
        print(kind, len(b), b.wrong.sum(), b.channel1.min(), b.channel1.max())
        for axis, g in [
            ("all", np.ones(len(b))),
            ("jump", b.jump),
            ("dy", pd.qcut(b.y1 - b.y2, 4)),
            ("displacement", pd.qcut(b.displacement, 4)),
            ("magnitude", np.floor(b.W)),
        ]:
            for label, d in b.groupby(g, observed=True):
                if len(d) < 5:
                    continue
                rows.append(
                    dict(
                        cls=kind,
                        by=axis,
                        subset=str(label),
                        N=len(d),
                        label_changes=d.wrong.sum(),
                        median=d.delta.median(),
                        width=scatter(d.delta),
                        bias=d.after.median(),
                        after=scatter(d.after),
                        z68=scatter(d.norm),
                        tails=(abs(d.norm) > 3).mean(),
                    )
                )
    pd.DataFrame(rows).to_csv("tables/validation.csv", index=False)


if __name__ == "__main__":
    jobs = pd.read_csv("tables/folds.csv")
    m = json.load(open("tables/model.json"))
    uncertainty(jobs[jobs.train], m)
    transfer(jobs, m)
    audit(m)
