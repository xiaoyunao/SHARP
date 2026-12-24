"""Keep the pinned selector. Whiten local fits and profile out nightly constants with block covariance."""

import numpy as np, inspect
import search, refit, period_core as pc
from functools import lru_cache


@lru_cache(500)
def matrices(key):
    t = np.frombuffer(key, dtype=float)
    z = np.array([data[x] for x in t])
    C = np.diag(z[:, 0] ** 2) + sigma**2 * (z[:, 1, None] == z[:, 1])
    W = np.linalg.inv(C)
    return np.linalg.cholesky(W).T, W


def white(t):
    return matrices(t.astype(float).tobytes())[0]


def patch(fun, changes):
    src = inspect.getsource(fun)
    for old, new in changes:
        assert old in src
        src = src.replace(old, new)
    ns = dict(fun.__globals__, white=white)
    exec(src, ns)
    return ns[fun.__name__]


def configure(d, s):
    global data, sigma
    sigma = s
    data = dict(
        zip(d.emit - d.emit.min(), zip(d.err, d.night_id * 10000.0 + d.field_id))
    )
    assert len(data) == len(d)
    matrices.cache_clear()
    if hasattr(pc, "whitened"):
        return
    pc.whitened = True
    pc.fit = search.fit = refit.fit = patch(
        pc.fit,
        [
            ("x / err[:, None], y / err", "white(t)@x, white(t)@y"),
            ("residual / err", "white(t)@residual"),
        ],
    )
    search.profile = refit.profile = patch(
        search.profile,
        [
            ("w=e**-2", "L=white(t);W=L.T@L"),
            ("(B*w[:,None])/(w@B)", "W@B@np.linalg.inv(B.T@W@B)"),
            ("(y-B@(y@proj))/e", "L@(y-B@(y@proj))"),
            ("(X-(X@proj)@B.T)/e", "(X-(X@proj)@B.T)@L.T"),
        ],
    )
    search.held_night_test = patch(
        pc.held_night_test,
        [
            ("w = 1 / err[test] ** 2", "L=white(t[test]); w=(L.T@L).sum(axis=1)"),
            ("(y[test] - model - offset) ** 2", "(L@(y[test]-model-offset))**2"),
            (
                "(y[test] - np.average(y[test], weights=w)) ** 2",
                "(L@(y[test]-np.average(y[test],weights=w)))**2",
            ),
            ("weights.extend(w)", "weights.extend(np.ones(len(w)))"),
        ],
    )
    search.half_cycle_test = refit.half_cycle_test = patch(
        pc.half_cycle_test,
        [
            ("even_x / err[:, None], y / err", "white(t)@even_x, white(t)@y"),
            ("(y - even_x @ coefficients) / err", "white(t)@(y-even_x@coefficients)"),
        ],
    )
