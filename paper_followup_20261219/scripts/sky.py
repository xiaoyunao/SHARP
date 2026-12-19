"""Display-only processing of IMG. Never modify a FITS file. Run in scratch."""

import hashlib
from pathlib import Path
import pandas as pd
import numpy as np
from astropy.io import fits
from scipy.ndimage import maximum_filter, median_filter, gaussian_filter, zoom
from scipy.spatial import cKDTree
from PIL import Image

base = Path("/data/processed/2025/20251121")
path = base / "L1/OBJ_MP_0940_0273.fits.gz"
assert (
    hashlib.file_digest(path.open("rb"), "sha256").hexdigest()
    == "96da25874d57a4ca67580303af16d165b965565f15e12e8a3ab2114af6c874b6"
)


def scale(x):
    m = np.nanmedian(x)
    return m, 1.4826 * np.nanmedian(abs(x - m))


def aperture(d, x, y):
    i, j = round(x) - 1, round(y) - 1
    b = d[j - 16 : j + 17, i - 16 : i + 17]
    yy, xx = np.mgrid[-16:17, -16:17]
    rr = xx**2 + yy**2
    c = (b - np.median(b[(rr >= 100) & (rr < 225)])) * (rr <= 36)
    return c.sum(), (c * xx).sum() / c.sum(), (c * yy).sum() / c.sum()


def seams(d):
    return [
        np.median(d[:, j : j + 24]) - np.median(d[:, j - 24 : j])
        for j in range(1152, 9216, 1152)
    ] + [np.median(d[4616:4640]) - np.median(d[4592:4616])]


def model(b, flag):
    # 16 x 64 cells of 72 x 72. Use 4 extra rows on each end only for extrapolation.
    def cells(a):
        return a[4:-4].reshape(64, 72, 16, 72)

    def grid(a):
        return np.nanmedian(cells(a), axis=(1, 3))

    def expand(a):
        return np.pad(
            zoom(a, 72, order=1, grid_mode=True, mode="nearest"),
            ((4, 4), (0, 0)),
            mode="edge",
        )

    c = np.where(np.isfinite(b) & (flag == 0), b, np.nan)
    m = grid(c)
    m = np.where(np.isfinite(m), m, np.nanmedian(c))
    diff = c - expand(m)
    _, s = scale(diff)
    mask = (maximum_filter(np.nan_to_num(abs(diff), nan=0), size=13) > 3.8 * s) | (
        maximum_filter(np.nan_to_num(diff, nan=0), size=43) > 40 * s
    )
    mask[:, np.nanmedian(abs(diff), axis=0) > 2 * s] = True
    c[mask] = np.nan
    med = grid(c)
    m = np.where(np.isfinite(med), med, m)
    smooth = gaussian_filter(
        median_filter(m, size=3, mode="nearest"), 0.65, mode="nearest"
    )
    return expand(smooth), np.isfinite(c)


with fits.open(path) as h:
    original = h["IMG"].data.astype("f4")
    flag = h["FLG"].data
    assert original.shape == flag.shape == (9232, 9216)
flat = fits.getdata(base / "CAL/flat.fits.gz", 1)
assert flat.shape == original.shape
cat = fits.getdata(base / "L2/OBJ_MP_0940_0273_cat.fits.gz")
x, y = cat["X_Win"], cat["Y_Win"]
good = (
    (cat["Flag"] == 0)
    & (cat["Class_ANN"] > 0.95)
    & (cat["Mag_Aper4"] > 14)
    & (cat["Mag_Aper4"] < 17.5)
    & (x > 20)
    & (y > 20)
    & (x < 9196)
    & (y < 9212)
)
dist = cKDTree(np.c_[x, y]).query(np.c_[x, y], k=2)[0][:, 1]
good &= dist > 22
out = original.copy()
geo = []
phot = []
for k in range(16):
    y0 = k // 8 * 4616
    x0 = k % 8 * 1152
    rx = k % 8 * 1250 + (27 if k % 8 < 4 else 71)
    ry = k // 8 * 4784
    geo.append([k + 1, rx, rx + 1152, ry, ry + 4616, x0, x0 + 1152, y0, y0 + 4616])
    sl = np.s_[y0 : y0 + 4616, x0 : x0 + 1152]
    b = original[sl]
    bg, ok = model(b, flag[sl])
    out[sl] = b - bg
    stars = good & (x > x0) & (x <= x0 + 1152) & (y > y0) & (y <= y0 + 4616)

    def flux(a):
        return np.array([aperture(a, i, j)[0] for i, j in zip(x[stars], y[stars])])

    dm = -2.5 * np.log10(flux(out) / flux(original))
    phot.append(
        [
            k + 1,
            ok.mean(),
            *scale(b[ok]),
            *scale(out[sl][ok]),
            np.nanmedian(flat[sl]),
            stars.sum(),
            *scale(dm),
            np.nanmedian((cat["Mag_Aper4"] - cat["Mag_PSF"])[stars]),
        ]
    )
    print(k, phot[-1], flush=True)
pd.DataFrame(
    geo, columns="channel raw_x0 raw_x1 raw_y0 raw_y1 x0 x1 y0 y1".split()
).to_csv("channel_geometry.csv", index=False)
pd.DataFrame(
    phot,
    columns="channel sky_fraction before_med before_mad_sigma after_med after_mad_sigma flat_median n_stars delta_mag delta_mag_mad_sigma aperture_minus_psf".split(),
).to_csv("channel_photometry.csv", index=False)
pd.DataFrame({"before": seams(original), "after": seams(out)}).to_csv(
    "seams.csv", index=False
)
cent = []
for r in pd.read_csv("fig01_sources.csv").itertuples():
    a = np.array(aperture(original, r.x_win_px, r.y_win_px))
    b = np.array(aperture(out, r.x_win_px, r.y_win_px))
    cent.append(
        [r.panel, r.asteroid_name, -2.5 * np.log10(b[0] / a[0]), *list(b[1:] - a[1:])]
    )
pd.DataFrame(cent, columns="panel target delta_mag delta_x delta_y".split()).to_csv(
    "centers.csv", index=False
)
# Original 6x6 binning including the original top-row truncation. One transfer for all channels.
v = out[:-4].reshape(1538, 6, 1536, 6).mean(axis=(1, 3))
m, s = scale(v)
d = np.clip((v - m + 1.65 * s) / (9 * s), 0, 1)
Image.fromarray(np.uint8(np.nan_to_num(d[::-1]) * 255)).resize(
    (1589, 1592), Image.Resampling.NEAREST
).save("sky.png")
