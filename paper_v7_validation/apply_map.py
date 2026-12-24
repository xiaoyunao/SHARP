"""Offline only. Write a separate product. Retain native input columns."""

from pathlib import Path
import json
import numpy as np
import pandas as pd
from response_map import predict, basis


def apply(df, root):
    out = df.copy()
    if "correction" in df:
        raise ValueError("already corrected")
    m = json.loads((root / "model.json").read_text())
    z = pd.read_csv(root / "noise.csv").iloc[0]
    x, y = df.x_win_px, df.y_win_px
    ok = (
        x.between(25, 9191)
        & y.between(25, 9207)
        & (df.flux_aper4 > 0)
        & (df.fluxerr_aper4 > 0)
        & df.flag.eq(0)
    )
    for col in ["flag_iso", "flag_iso_num"]:
        if col in df:
            ok &= df[col].eq(0)
    out["supported"] = ok
    B = basis(x, y)
    V = np.loadtxt(root / "covariance.csv", delimiter=",")
    out["map_sigma_mag"] = np.where(ok, np.sqrt(np.sum((B @ V) * B, axis=1)), np.nan)
    out["correction"] = np.where(ok, -predict(x, y, m, "smoothnative"), np.nan)
    out["newflux"] = df.flux_aper4 * 10 ** (-0.4 * out.correction)
    out["independent"] = (
        np.hypot(df.fluxerr_aper4 / df.flux_aper4 * z.scale, z.floor * np.log(10) / 2.5)
        * out.newflux
    )
    out["field_sigma_mag"] = np.where(ok, z.field, np.nan)
    return out


if __name__ == "__main__":
    import sys

    src, dst = map(Path, sys.argv[1:3])
    d = pd.read_csv(src)
    a = apply(d, Path(__file__).parent / "tables")
    np.testing.assert_allclose(
        a.loc[a.supported, "newflux"] * 10 ** (0.4 * a.loc[a.supported, "correction"]),
        d.loc[a.supported, "flux_aper4"],
    )
    a.to_csv(dst, mode="x", index=False)
