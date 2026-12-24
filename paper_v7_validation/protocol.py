"""Derived compact checks independent of the live station for the release."""

from pathlib import Path
import pandas as pd, numpy as np, json, hashlib, sys
from apply_map import apply
from response_map import amp, basis, predict

root = Path("tables")


def read(n):
    f = root / (n + ".csv")
    return pd.read_csv(f if f.exists() else str(f) + ".gz", low_memory=False)


def integrity():
    files = sorted(
        f
        for base in ["tables", "figures"]
        for f in Path(base).iterdir()
        if f.is_file() and f.suffix != ".md"
    )
    hashes = "".join(
        hashlib.sha256(f.read_bytes()).hexdigest() + "  " + str(f) + "\n" for f in files
    )
    if "--record" in sys.argv:
        Path("products.sha256").write_text(hashes)
    else:
        assert hashes == Path("products.sha256").read_text()
    for f in files:
        if ".csv" in f.name:
            assert len(pd.read_csv(f, low_memory=False)) > 0, f
        if f.suffix in [".pdf", ".png"]:
            assert f.stat().st_size > 9000
    print(len(files), "products")


def stellar():
    a = read("design")
    assert a.eid.is_unique and len(a) == 670 and a.night.nunique() == 168
    assert a.weight.sum() == 53398 and not a.duplicated(["night", "quartile"]).any()
    np.testing.assert_allclose(a.weight * a.probability, 1)
    b = read("folds")
    assert set(b.eid) == set(a.eid)
    t = b[b.train]
    h = read("held_frames")
    assert (
        t.usable.all()
        and t.night.max() < 20260901
        and (t.night % 5 != 0).all()
        and (t.field % 5 != 0).all()
    )
    assert not set(h.eid) & set(t.eid)
    assert h.closure.max() < 0.0001 and np.max(abs(h.error - 1)) < 0.001
    assert len(read("jobs")) == 1520 and len(read("stages")) == 192
    assert len(read("support")) == 1520 * 16
    a = read("repeat")
    q = (
        a[(a.level == "benchmark") & (a.model == "delta")]
        .set_index("cls")
        .loc[["same", "night", "field", "both"]]
    )
    assert list(q.edges) == [2181, 1707, 1405, 1020]
    np.testing.assert_allclose(q.common, [0.0087, 0.0131, 0.0578, 0.0607], atol=0.000051)
    np.testing.assert_allclose(q.p90, [0.0318, 0.0455, 0.132, 0.1422], atol=0.000051)
    a = read("detector")
    assert len(a) == 256 and a.N.min() > 10
    assert read("channel_tracks").points.sum() == 52271
    assert (read("noise").iloc[0] > 0).all()
    assert list(amp([1152.49, 1152.51, 9216], [4616.49, 4616.51, 9232])) == [0, 9, 15]
    print("sampling, baseline, detector and held epochs OK")


def depth():
    old = read("old_depth")
    assert old.n.sum() == 810323 and len(old) == 168 and (old.old_signed < 0).sum() == 167
    np.testing.assert_allclose(
        old.old_signed.quantile([0.05, 0.5]), [-0.1114, -0.0212], atol=0.000051
    )
    np.testing.assert_allclose(
        np.quantile(old.limit, 0.5, method="inverted_cdf"), 18.7433, atol=0.000051
    )
    a = read("depth_frames")
    assert len(a) == 670 and a.eid.is_unique
    b = read("channels")
    assert not b.duplicated(["eid", "ch"]).any()
    assert (
        a.channels.fillna(0).values == a.eid.map(b.groupby("eid").valid.sum()).fillna(0).values
    ).all()
    c = b[b.valid]
    np.testing.assert_allclose(c.corrected - c.native, c.correction, atol=2e-6)
    np.testing.assert_allclose(
        c.F5 / np.sqrt(c.robust_sb**2 + c.F5 * c.eta / c.gain), 5, rtol=1e-6
    )
    q = read("recovery")
    assert len(q) == 8 and q.level.is_unique and (q.N > 1000).all()
    assert (np.diff(q.sn) < 0).all() and q.sn.iloc[-1] < 0.3
    print("depth coverage, flux scale, shot noise and injection controls OK")


def periods():
    q = read("epochs")
    assert len(q) == 456 and q.input_row.is_unique and not q.duplicated(["number", "eid"]).any()
    assert list(q.groupby("number").size()) == [48, 44, 52, 65, 97, 77, 73]
    mix = q.groupby(["number", "night"]).field.nunique()
    sel = q.set_index(["number", "night"]).loc[mix[mix > 1].index]
    assert sorted(sel.groupby(level=[0, 1]).size()) == sorted(
        [6, 12, 13, 18, 11, 17, 14, 4, 6, 11, 6]
    )
    d = q.rename(
        columns=dict(x="x_win_px", y="y_win_px", flux="flux_aper4", fluxerr="fluxerr_aper4")
    ).drop(columns=["correction"])
    r = apply(d, root)
    np.testing.assert_allclose(r.newflux, q.fnew, rtol=2e-6)
    np.testing.assert_allclose(q.corrected, 22.5 - 2.5 * np.log10(q.fnew), atol=1e-4)
    np.testing.assert_allclose(q.W, q.corrected - q.correction)
    try:
        apply(r, root)
    except ValueError:
        pass
    else:
        raise AssertionError("double application allowed")
    bad = d.iloc[:2].copy()
    bad["flag"] = [1, 0]
    bad.iloc[1, bad.columns.get_loc("x_win_px")] = 1
    assert apply(bad, root).newflux.isna().all()
    a = read("native")
    assert len(a) == 35
    t = a[a.number == 197072].set_index("mode").loc[["A", "B", "D1", "D2", "C"]]
    np.testing.assert_allclose(
        t.P_h, [1.049060, 1.049058, 8.495607, 8.495625, 8.495760], atol=0.000002
    )
    np.testing.assert_allclose(t.delta_bic_next, [5.70, 8.47, 14.54, 24.68, 24.40], atol=0.02)
    for tag in ["native", "rerun"]:
        z = read(tag)
        u = read(tag + "_omit")
        assert (
            not z.duplicated(["number", "mode"]).any()
            and not u.duplicated(["number", "mode", "night"]).any()
        )
        for k in z[z.number.isin(q.number)].itertuples():
            assert len(u[(u.number == k.number) & (u["mode"] == k.mode)]) == k.nights
    b = read("transitions")
    assert len(b) == 855 and b.number.is_unique and b.points.sum() == 52271
    assert (
        b.A.sum() == 86
        and b.C.sum() == 109
        and (b.A & b.C).sum() == 83
        and (b.A == b.stable).all()
    )
    assert b.A_result.isin(["direct", "double"]).sum() == 79
    assert len(read("rerun")) == b.supported.sum() * 2
    replay = read("reproduced")
    for m in ["A", "C"]:
        u = replay[replay["mode"] == m].set_index("number")
        assert len(u) == 855 and (u.loc[b.number, "selected"].values == b[m].values).all()
        assert (
            np.max(
                abs(24 / u.loc[b.number, "P_h"].values - 24 / b[m + "_h"])
                * u.loc[b.number, "span_d"].values
            )
            < 1e-4
        )
    z = read("confusion")
    assert (z.groupby(["number", "mode", "truth", "stage"])["count"].sum() == 300).all() and len(
        z
    ) == 512
    print("epochs, reversible correction, periods, gates, trials and census OK")


if __name__ == "__main__":
    stellar()
    depth()
    periods()
    integrity()
