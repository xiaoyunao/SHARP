from parent import load
import numpy as np, pandas as pd, healpy as hp
from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u
from pathlib import Path

d = pd.read_parquet("private/audit.parquet")
c = load()
assert np.array_equal(c.input_row, d.input_row[d.keep])
d["cross"] = d.target_ring != d.source_ring
d["wrap"] = np.abs(np.minimum(d.obs_ra_win_deg, 360 - d.obs_ra_win_deg))
d["month"] = d.night_id // 100
d["W"] = pd.cut(d.mag_aper4, [-np.inf, 9.5, 12, 14, 16, 18, 20, 22, np.inf])
for col in ["month", "flag", "W", "propagated", "cross"]:
    d.groupby(col, dropna=False).keep.agg(["size", "sum"]).to_csv(
        "tables/by_" + col + ".csv"
    )
lost = d[~d.key.isin(c.key)]
print(
    "lost", len(lost), lost.key.nunique(), lost.key.value_counts().value_counts().head()
)
lost.groupby("key").agg(rows=("key", "size"), nights=("night_id", "nunique")).to_csv(
    "tables/lost.csv.gz"
)
sample = d[(d.night == "20251121") & d.source_file.str.contains("0940_0273")].copy()
supplied = pd.read_csv("inputs/fig01_sources.csv", dtype={"asteroid_number": str})
for r in supplied.itertuples():
    h = sample[sample.key == r.asteroid_number]
    assert (
        len(h) == 1
        and h.keep.item()
        and abs(h.x_win_px.item() - r.x_win_px) < 0.001
        and abs(h.y_win_px.item() - r.y_win_px) < 0.001
    )
sample["inset"] = sample.key.map(supplied.set_index("asteroid_number").panel).fillna(
    "cross"
)
sample["plot_order"] = sample.index
cols = "input_row key objID x_win_px y_win_px gaia_id sep propagated keep".split()
sample[cols + ["inset"]].to_csv("tables/fig01.csv", index=False)
print(sample[~sample.keep][cols].to_string(index=False))
f = d[(d.night == "20251121") & d.source_file.str.contains("0940_0273")]
# Independent spherical check (including reference positions, displaced stars and seams).
targets = pd.concat(
    [
        d[d.keep].nsmallest(4, "sep"),
        d[~d.keep].nlargest(4, "sep"),
        d.nlargest(2, "pm"),
        d[d.cross].nlargest(3, "pm"),
        d.nsmallest(2, "wrap"),
        d[~d.propagated].nsmallest(2, "sep"),
        d.nlargest(1, "sep"),
        sample[~sample.keep],
    ]
).drop_duplicates("input_row")
rows = []
for r in targets.itertuples():
    q = SkyCoord(r.obs_ra_win_deg * u.deg, r.obs_dec_win_deg * u.deg)
    utc = Time(r.utc, format="mjd", scale="utc")
    best = (1e6, 0)
    for i in hp.query_disc(
        32,
        q.cartesian.xyz.value,
        np.deg2rad((r.sep + 130) / 3600),
        inclusive=True,
        fact=4,
    ):
        a = np.load(f"private/tiles/{i}.npy").view(np.recarray)
        j = np.abs(a.dec - r.obs_dec_win_deg) < (r.sep + 130) / 3600
        b = a[j]
        if not len(b):
            continue
        p = SkyCoord(b.ra * u.deg, b.dec * u.deg)
        b = b[p.separation(q).arcsec < r.sep + 130]
        if not len(b):
            continue
        w = np.isfinite(b.pmra + b.pmdec)
        pm = u.mas / u.yr
        p = SkyCoord(
            b.ra * u.deg,
            b.dec * u.deg,
            pm_ra_cosdec=np.where(w, b.pmra, 0) * pm,
            pm_dec=np.where(w, b.pmdec, 0) * pm,
            obstime=Time(2016, format="jyear", scale="tcb"),
        )
        dist = p.apply_space_motion(new_obstime=utc.tcb).separation(q).arcsec
        k = dist.argmin()
        best = min(best, (dist[k], int(b.id[k])))
    assert (
        best[1] == r.gaia_id
        and abs(best[0] - r.sep) < 0.0001
        and (best[0] > 1) == r.keep
    ), (r, best)
    rows.append(
        [
            r.input_row,
            r.gaia_id,
            r.sep,
            best[0],
            r.pm,
            r.propagated,
            r.cross,
            r.wrap,
            r.keep,
        ]
    )
pd.DataFrame(
    rows,
    columns="input_row gaia_id sep independent pm propagated cross wrap_deg keep".split(),
).to_csv("tables/independent.csv", index=False)
print("check", len(rows))
s = pd.read_parquet("private/shift_match.parquet")
m = pd.read_csv("tables/shift_trials.csv")
a = d[d.eid.isin(m.eid)]
print(
    "control", len(a), a.keep.sum(), len(s[s.offset == 0]), s[s.offset == 0].keep.sum()
)
d[d.key.isin(["80605", "104179", "159781", "190434", "194592"])][
    cols + ["night", "eid", "flag"]
].to_csv("tables/examples.csv", index=False)
