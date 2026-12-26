"""Physical profile likelihood and withheld-night diagnostics. No reference inputs."""

import sys

sys.path.insert(0, "inputs")
import numpy as np
from scipy.signal import find_peaks
from scipy.optimize import brentq, minimize_scalar
from types import SimpleNamespace as NS
from period_core import phase_gap, design
from functools import lru_cache

K = 2.5 / np.log(10.0)
G = np.linspace(-0.25, 1.0, 51)
G[16] = 0.15


def law(alpha):
    x = np.tan(alpha / 2)
    a = np.exp(-3.33 * x**0.63)
    b = np.exp(-1.87 * x**1.22)
    return a, b - a


def waves(t, f, k=2):
    v = 2 * np.pi * t[:, None] * f * np.arange(1, k + 1)
    return np.stack((np.cos(v), np.sin(v)), axis=2).reshape(len(t), 2 * k)


class Model:
    def __init__(self, d, t):
        self.t = t
        self.e = d.err.to_numpy(float)
        self.y = d.mag_aper4.to_numpy(float)
        self.n = d.night_id.to_numpy()
        self.D = d.D.to_numpy()
        self.a, self.b = law(d.alpha.to_numpy())
        assert np.min(self.a - 0.25 * self.b) > 0 and np.min(self.a + self.b) > 0
        # Each column contains the data reduced at one phase slope.
        self.bank = (self.y - self.D)[:, None] + K * np.log(
            self.a[:, None] + self.b[:, None] * G
        )
        self.bank /= self.e[:, None]
        self.ones = 1 / self.e
        self.mean = self.ones / np.linalg.norm(self.ones)
        self.z = self.bank - self.mean[:, None] * (self.mean @ self.bank)
        self.norm = (self.z * self.z).sum(0)
        self.gridmin = np.full(len(G), np.inf)
        self.gridf = np.zeros(len(G))

    def reduced(self, g):
        return self.y - self.D + K * np.log(self.a + self.b * g)

    def grid(self, f, record=False):
        # Weighted orthogonal projection, same QR for all G including fixed B.
        b, c = [], []
        for h in np.array_split(f, 1 + len(f) // 768):
            a = h[:, None] * (2 * np.pi * self.t)
            x, y = np.cos(a), np.sin(a)
            X = (
                np.stack((x, y, x * x - y * y, 2 * x * y), axis=2)
                / self.e[None, :, None]
            )
            X -= self.mean[None, :, None] * (self.mean @ X)[:, None, :]
            q = np.linalg.qr(X, mode="reduced")[0]
            z = q.swapaxes(1, 2) @ self.z
            val = self.norm - np.einsum("ijk,ijk->ik", z, z)
            b.extend(val[:, 16])
            if record:
                j = val.argmin(0)
                v = val[j, np.arange(len(G))]
                self.gridf = np.where(v < self.gridmin, h[j], self.gridf)
                self.gridmin = np.minimum(v, self.gridmin)
            # Interpolate around the discrete minimum. Finalists use the exact law.
            j = val.argmin(1)
            i = np.arange(len(h))
            m = val[i, j]
            jl = j.clip(1, len(G) - 2)
            l, u, r = [val[i, jl + k] for k in (-1, 0, 1)]
            step = np.clip(0.5 * (l - r) / np.maximum(l + r - 2 * u, 1e-15), -1, 1)
            best = np.minimum(m, u + 0.5 * step * (r - l + step * (l + r - 2 * u)))
            assert np.all(best <= val[:, 16] + 1e-7)
            c.extend(best)
        return np.array(b), np.array(c)

    def fit(self, f, mode, k=2, forced=None, y=None):
        X = (
            np.column_stack((np.ones(len(self.t)), waves(self.t, f, k)))
            if f
            else np.ones((len(self.t), 1))
        )
        Xw = X / self.e[:, None]
        # Positive f-1 windows may approach zero. Match period_core.fit there.
        if 0 < f < 0.2 and np.linalg.cond(Xw) > 1e8:
            return NS(f=f, chi=np.inf, bic=np.inf, edge=True)
        Q, R = np.linalg.qr(Xw)
        g = 0.15
        if forced is not None:
            g = forced
        elif mode == "C":
            # Optimize log phase law after projecting out all linear terms.
            proj = Q.T @ self.bank
            vals = (self.bank * self.bank).sum(0) - (proj * proj).sum(0)
            idx = vals.argmin()

            def deriv(g):
                z = self.reduced(g) / self.e
                return (z - Q @ (Q.T @ z)) @ (self.b / (self.a + g * self.b) / self.e)

            lo, hi = G[max(idx - 1, 0)], G[min(idx + 1, len(G) - 1)]
            g = (
                lo
                if deriv(lo) >= 0
                else hi if deriv(hi) <= 0 else brentq(deriv, lo, hi, xtol=1e-10)
            )
        z = self.reduced(g)
        if y is not None:
            z = z + (y - self.y)
        beta = np.linalg.solve(R, Q.T @ (z / self.e))
        res = z - X @ beta
        chi = np.sum((res / self.e) ** 2)
        if mode == "C" and forced is None:
            assert chi <= vals[16] + 1e-5, (f, chi, vals[16], g, np.linalg.cond(R))
        npar = X.shape[1] + (mode == "C") + int(bool(f))
        return NS(
            f=f,
            g=g,
            beta=beta,
            res=res,
            chi=chi,
            bic=chi + npar * np.log(len(res)),
            k=k,
            edge=False,
        )

    def refine(self, f, w, mode, k=2):
        if not w:
            q = self.fit(f, mode, k)
            q.edge = True
            return q
        grid = np.linspace(max(1e-6, f - w), f + w, 13)
        fits = [self.fit(x, mode, k) for x in grid]
        i = np.argmin([q.chi for q in fits])
        if i in (0, 12):
            fits[i].edge = True
            return fits[i]
        x = minimize_scalar(
            lambda v: self.fit(v, mode, k).chi,
            bounds=(grid[i - 1], grid[i + 1]),
            method="bounded",
            options={"xatol": 1e-10},
        ).x
        return self.fit(x, mode, k)

    def search(self, mode, F, v, T, omit=False, extra=()):
        inds = find_peaks(-v)[0]
        top = F[inds[np.argsort(v[inds])[: 4 if omit else 12]]]
        seeds = list(top)
        if not omit:
            seeds.extend([0.2, 24.0, *extra])
            for x in top[:2]:
                seeds.extend([x / 2, 2 * x, x - 1, x + 1])
        fits = [
            self.refine(x, min((0.14 if omit else 0.16) / T, x - 0.2, 24 - x), mode)
            for x in dict.fromkeys(seeds)
            if 0.2 <= x <= 24.0
        ]
        fits.sort(key=lambda q: q.chi)
        q = fits[0]
        if omit:
            return q
        return q, next(r for r in fits if abs(r.f - q.f) > 0.3 / T), fits

    def predict(self, test, q):
        pred = test.D - K * np.log(test.a + q.g * test.b) + q.beta[0]
        if q.f:
            pred += waves(test.t, q.f) @ q.beta[1:]
        return pred


def error(d, t, q, mode):
    X = design(t, d.night_id.values, q.f, q.k, "night" if mode == "A" else "constant")[
        0
    ]
    grad = (
        (
            waves(t, q.f, q.k)
            @ (
                np.arange(1, q.k + 1)[:, None]
                * q.beta[-2 * q.k :].reshape(-1, 2)[:, ::-1]
                * [1, -1]
            ).ravel()
        )
        * 2
        * np.pi
        * t
    )
    if mode == "C":
        a, b = law(d.alpha.values)
        X = np.column_stack((X, -K * b / (a + b * q.g)))
    J = np.column_stack((X, grad)) / d.err.values[:, None]
    if np.linalg.matrix_rank(J) < J.shape[1]:
        return np.nan
    return (
        24
        / q.f**2
        * np.sqrt(
            np.linalg.inv(J.T @ J)[-1, -1] * max(1, q.chi / (len(t) - J.shape[1]))
        )
    )


def stats(r):
    a = np.array(r)
    if not len(a):
        return [np.nan] * 5
    return [
        np.sqrt(a[:, 0].sum() / a[:, 1].sum()),
        int((a[:, 0] < a[:, 1]).sum()),
        *np.quantile(np.sqrt(a[:, 0] / a[:, 1]), [0.25, 0.5, 0.75]),
    ]


def validate(d, t, F, T, results, mandatory):
    info = {m: [] for m in results}
    for night in np.unique(d.night_id):
        mask = d.night_id.values != night
        tr = Model(d[mask], t[mask])
        te = Model(d[~mask], t[~mask])
        need = {m for m, (q, r) in results.items() if mandatory or not r["cheap_fail"]}
        if need:
            vals = dict(zip("BC", tr.grid(F)))
        for m, (q, r) in results.items():
            w = te.e**-2

            def score(pred, center=False):
                z = te.y - pred
                if center:
                    z -= np.average(z, weights=w)
                return np.sum(w * z * z)

            def hits(f):
                return (
                    abs(f - q.f) < 0.25 / T,
                    min(abs(f - x) for x in (q.f, 2 * q.f, q.f / 2)) < 0.25 / T,
                    abs(abs(f - q.f) - 1) < 0.25 / T,
                )

            h = tr.refine(q.f, 0.25 / T, m)
            ok = (
                phase_gap(tr.t, q.f) <= 0.5
                and not h.edge
                and abs(h.f - q.f) <= 0.25 / T
            )
            null = score(tr.predict(te, tr.fit(0, m)))
            local = tr.predict(te, h)
            row = dict(
                night=int(night),
                valid=ok,
                shape=score(local, True),
                baseline=score(0, True),
                absolute=score(local),
                null=null,
                weight=w.sum(),
            )
            if m in need:
                blind = tr.search(m, F, vals[m], T, True)
                same, family, daily = hits(blind.f)
                row.update(
                    same=same,
                    family=family,
                    daily=daily,
                    blind=score(tr.predict(te, blind)),
                    cpd=blind.f,
                )
            info[m].append(row)
    for m, (q, r) in results.items():
        rows = info[m]
        valid = [a for a in rows if a["valid"]]
        r["cv_nights"] = len(valid)
        for key, col in [
            ("shape", "cv_conditional_rmse_mag"),
            ("baseline", "cv_null_rmse_mag"),
        ]:
            r[col] = (
                np.sqrt(sum(a[key] for a in valid) / sum(a["weight"] for a in valid))
                if valid
                else np.nan
            )
        for key in ["absolute", "blind"]:
            if key not in rows[0]:
                continue
            # Blind predictions use the independent full-grid winner on each training set.
            rs = rows if key == "blind" else valid
            r[key + "_folds"] = len(rs)
            for suffix, value in zip(
                ["ratio", "improved", "q25", "median", "q75"],
                stats([(a[key], a["null"]) for a in rs]),
            ):
                r[key + "_" + suffix] = value
            for what in (key, "null"):
                r[key + "_" + what + "_rms"] = (
                    np.sqrt(sum(a[what] for a in rs) / sum(a["weight"] for a in rs))
                    if rs
                    else np.nan
                )
        if "blind" in rows[0]:
            for k in ("same", "family", "daily"):
                r["loo_" + k] = sum(int(a[k]) for a in rows)
    return info
