"""Faint selection at one random processed epoch per available night, independent of the parent flux."""

from gaia import *

epochs = pd.read_csv("private/meta.csv").eid
dd = (
    a.loc[sorted(epochs)].sample(frac=1, random_state=311).drop_duplicates("noon_night")
)
seen = defaultdict(set)
for fn in sorted(Path("matched").glob("*.parquet")):
    b = pd.read_parquet(fn, columns=["eid", "star"])
    for i, j in b[b.eid.isin(dd.index)].values:
        seen[i].add(j)
rows = []
for i, r in dd.iterrows():
    t = hp.query_disc(
        32,
        hp.ang2vec(r.center_ra, r.center_dec, lonlat=True),
        np.deg2rad(1.1),
        inclusive=True,
    )
    g = np.concatenate([np.load(f"tiles/{j}.npy") for j in t]).view(np.recarray)
    dt = (r.mid - 61041.5) / 365.25 + 10
    ra = g.ra + dt * g.pmra / 3.6e6 / np.cos(np.deg2rad(g.dec))
    de = g.dec + dt * g.pmdec / 3.6e6
    x = g.bp_rp - 0.340674898
    w = (
        g.phot_g_mean_mag
        + 0.1136777774
        + np.polyval([-0.03971196, 0.19464851, -0.11042587, -0.03542586], x)
    )
    amp = np.sqrt(g.phot_g_n_obs) / g.phot_g_mean_flux_over_error
    # Inner cells avoid cutting on centroid noise near thinning boundaries
    use = (
        (np.linalg.norm(xyz(ra, de) - xyz(r.center_ra, r.center_dec), axis=1) < 3600)
        & (g.duplicated_source == 0)
        & (np.abs(g.pmra) + np.abs(g.pmdec) < 150)
        & (x > 0.5)
        & (x < 2.5)
        & (amp < 0.12)
        & (amp > 0)
        & (g.phot_g_n_obs > 8)
        & (ra * 50 % 1 > 0.03)
        & (ra * 50 % 1 < 0.12)
        & (de * 50 % 1 > 0.03)
        & (de * 50 % 1 < 0.29)
    )
    for k in np.arange(12, 21, 0.5):
        ids = g.source_id[use & (w >= k) & (w < k + 0.5)]
        rows.append([i, k + 0.25, len(ids), len(seen[i].intersection(ids))])
pd.DataFrame(rows, columns=["eid", "W", "parent", "usable"]).to_csv(
    "private/parent.csv", index=False
)
