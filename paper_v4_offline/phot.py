import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from astropy.time import Time
from astropy.coordinates import angular_separation
from pathlib import Path


def mad(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


a = pd.read_csv("private/five.csv")
out = []
for k, g in a.groupby("key"):
    stars = []
    rows = []
    for r in g.itertuples():
        z = np.load("pixels/%d.npz" % r.input_row)
        assert z["objID"][0] == r.obj_id
        x, y = z["X_Win"], z["Y_Win"]
        d = np.hypot(x - x[0], y - y[0])
        p = z["chip"].astype(float)
        yy, xx = np.indices(p.shape) - 18
        xx = xx + round(x[0]) - x[0]
        yy = yy + round(y[0]) - y[0]
        rad = np.hypot(xx, yy)
        ann = p[(rad > 10) & (rad < 17)]
        sky = np.nanmedian(ann)
        noise = mad(ann[np.isfinite(ann)])
        bc = np.nanmedian(p[abs(yy[:, 0]) > 6], axis=0) - sky
        flux = np.where(rad < 4, np.maximum(0, p - sky), 0)
        cen = np.hypot((flux * xx).sum(), (flux * yy).sum()) / flux.sum()
        f = z["FWHM"]
        mag = z["Mag_Aper4"]
        ok = (d > 32) & (abs(mag - mag[0]) < 1.5)
        net = np.sum((p - sky)[rad < 5])
        row = dict(
            pixel_mag=-2.5 * np.log10(net) if net > 0 else np.nan,
            input_row=r.input_row,
            xy_delta_px=np.hypot(x[0] - r.x_win_px, y[0] - r.y_win_px),
            sep_as=np.rad2deg(
                angular_separation(
                    *np.deg2rad(
                        [z["RA_Win"][0], z["DEC_Win"][0], r.pred_ra_deg, r.pred_dec_deg]
                    )
                )
            )
            * 3600,
            mid_delta_s=(
                Time([str(z[i]) for i in ["start", "stop"]]).mjd.mean() - r.utc
            )
            * 86400,
            mag_delta=mag[0] - r.mag_aper4,
            edge_px=min(x[0] - 1, y[0] - 1, 9216 - x[0], 9232 - y[0]),
            sky=sky,
            sky_sigma=noise,
            col_sigma=max(abs(bc[15:22])) / noise,
            centroid_px=cen,
            invalid_pixels=(~np.isfinite(p)).sum(),
            nearest_px=min(d[1:], default=np.nan),
            psf_px=f[0],
            psf_ratio=f[0] / np.median(f[ok]),
        )
        for i in "35":
            c = z["Mag_Aper" + i] - mag
            sel = (d > 32) & (z["MagErr_Aper4"] < 0.05) & np.isfinite(c) & (abs(c) < 1)
            row["field_n" + i] = sel.sum()
            if sel.sum() >= 10:
                row["field_offset" + i] = np.median(c[sel])
                row["growth_resid" + i] = c[0] - np.median(c[sel])
                row["growth_scatter" + i] = mad(c[sel])
        rows.append(row)
        s = pd.DataFrame(
            {
                i: z[i].astype(float)
                for i in [
                    "RA_Win",
                    "DEC_Win",
                    "Mag_Aper3",
                    "Mag_Aper4",
                    "Mag_Aper5",
                    "MagErr_Aper4",
                ]
            }
        )
        s["night"] = r.night_id
        s["input_row"] = r.input_row
        stars.append(
            s[
                (d > 32)
                & (s.MagErr_Aper4 < 0.05)
                & (s.MagErr_Aper4 > 0)
                & (s.Mag_Aper4 > 14)
                & (s.Mag_Aper4 < 18.5)
            ]
        )
    s = pd.concat(stars, ignore_index=True)
    ra, de = np.deg2rad(s.RA_Win), np.deg2rad(s.DEC_Win)
    tr = cKDTree(np.c_[np.cos(ra) * np.cos(de), np.sin(ra) * np.cos(de), np.sin(de)])
    s["id"] = [min(v) for v in tr.query_ball_tree(tr, np.deg2rad(0.8 / 3600))]
    s = s[~s.duplicated(["input_row", "id"], keep=False)].copy()
    s = s[s.groupby("id").input_row.transform("size") >= 3].copy()
    s["long"] = s.groupby("id").night.transform("nunique") >= 3
    for i in "345":
        col = "Mag_Aper" + i
        s["d" + i] = s[col] - s.groupby("id")[col].transform("median")
    s = s[s.groupby("id").d4.transform(lambda x: mad(x.to_numpy())) < 0.04]
    b = pd.DataFrame(rows).set_index("input_row")
    b["n_long"] = s.groupby("input_row").long.sum()
    for i in "345":
        b["long_zp" + i] = s[s.long].groupby("input_row")["d" + i].median()
    b["n_comp"] = s.groupby("input_row").size()
    b["comp_scatter"] = s.groupby("input_row").d4.apply(lambda x: mad(x.to_numpy()))
    for i in "345":
        b["zp" + i] = s.groupby("input_row")["d" + i].median()
    out.append(b)
pd.concat(out).to_csv("private/checks.csv")
