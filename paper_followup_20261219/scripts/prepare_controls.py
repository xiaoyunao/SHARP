"""Match a known three-frame control on the same visits, closest in W and predicted speed."""

import pandas as pd
import numpy as np
from annual import P

v = pd.read_parquet(P / "triples.parquet")
m = pd.read_csv(P / "morph.csv")
out = []
for tid, x in m[m.full].groupby("trk_sub"):
    f = x.image.str.replace(".fits", "_cat.fits", regex=False).tolist()
    if len(f) != 3:
        continue
    b = v[
        (v.night == str(x.night.iloc[0]))
        & (v.f0 == f[0])
        & (v.f1 == f[1])
        & (v.f2 == f[2])
    ]
    if not len(b):
        continue
    speed = (
        np.hypot(
            (x.ra.iloc[-1] - x.ra.iloc[0]) * np.cos(np.deg2rad(x.dec.mean())),
            x.dec.iloc[-1] - x.dec.iloc[0],
        )
        * 150
        / (x.header_mjd.iloc[-1] - x.header_mjd.iloc[0])
    )
    j = ((b.mag - x.mag.median()).abs() + 0.07 * (b.mu - speed).abs()).idxmin()
    r = b.loc[j]
    out.append(
        dict(
            night=x.night.iloc[0],
            paired_with=tid,
            sid=r.sid,
            dm=r.mag - x.mag.median(),
            dspeed=r.mu - speed,
            image_names=";".join(x.image),
            objids=";".join(str(int(r["o" + str(i)])) for i in range(3)),
        )
    )
pd.DataFrame(out).drop_duplicates("sid").to_csv(P / "control_input.csv", index=False)
