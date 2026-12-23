import pandas as pd, numpy as np
from astropy.io import fits
from blind import path, block

a = pd.read_csv("private/five.csv", dtype={"night": str})
rows = []
for r in a.itertuples():
    with fits.open(path(r.night) / "L2" / r.source_file, memmap=False) as h:
        t = h[1].data
        i = np.where(t["objID"] == r.obj_id)[0].item()
        d = np.hypot(t["X_Win"] - t["X_Win"][i], t["Y_Win"] - t["Y_Win"][i])
        ok = (
            (d > 32)
            & (t["Flag"] == 0)
            & (t["Flag_ISO"] == 0)
            & (t["Class_ANN"] > 0.85)
            & (abs(t["Mag_Aper4"] - r.mag_aper4) < 1.5)
            & (t["MagErr_Aper4"] < 0.08)
            & (t["MagErr_PSF"] < 0.08)
            & ~np.isin(t["objID"], list(block[r.night, r.source_file]))
        )
        delta = t["Mag_PSF"] - t["Mag_Aper4"]
        ix = np.where(ok & (abs(delta) < 1))[0]
        ix = ix[np.argsort(d[ix])[:100]]
        offset = np.median(delta[ix])
        rows.append(
            dict(
                input_row=r.input_row,
                ref_count=len(ix),
                ref_radius_px=d[ix[-1]] if len(ix) else np.nan,
                psf_raw=t["Mag_PSF"][i],
                psf_aperture_offset=offset,
                psf_on_aper4=t["Mag_PSF"][i] - offset,
                local_ratio=t["FWHM"][i] / np.median(t["FWHM"][ix]),
                ref_mad=1.4826 * np.median(abs(delta[ix] - offset)),
            )
        )
pd.DataFrame(rows).to_csv("private/field.csv", index=False)
