import trials, gls, numpy as np
from threadpoolctl import threadpool_limits

with threadpool_limits(1):
    d = next(
        d
        for _, _, d in trials.jobs("empirical")
        if d.groupby("night_id").field_id.nunique().max() > 1
    )
    t = (d.emit - d.emit.min()).values
    n = d.night_id.values
    y = d.mag_aper4.values.astype(float)
    e = d.err.values.astype(float)
    f = np.array([0.4, 2.0, 9.5, 22.3])
    orig = trials.search.profile(t, y, e, n, f)
    for s in (0.0, 0.06):
        gls.configure(d, s)
        power, null = trials.search.profile(t, y, e, n, f)
        np.testing.assert_allclose(
            null - power, [trials.search.fit(t, y, e, n, x).chi2 for x in f], rtol=1e-6
        )
        if s == 0:
            np.testing.assert_allclose(orig[0], power, rtol=1e-6)
