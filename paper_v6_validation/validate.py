from sample import *
import sys, json

o = Path(sys.argv[1])


def read(n):
    return pd.read_csv(o / (n + ".csv"))


def find(d, k):
    if isinstance(d, dict):
        for key, v in d.items():
            if key == k:
                return v
            child = find(v, k)
            if child is not None:
                return child


a = json.load(open(A / "annual_results.json"))
counts = {
    k: find(a, k) for k in ["yrNAssoc", "yrNKnown", "photometry_valid_positive_n"]
}
assert list(counts.values()) == [797887, 80591, 749575]
p = pd.read_csv(o / "points.csv.gz")
l = pd.read_csv(o / "ledger.csv.gz", low_memory=False)
assert (
    len(p) == 52271
    and p.number.nunique() == 855
    and not p.duplicated(["eid", "number"]).any()
)
assert (
    l.eid.is_unique
    and len(l) == 53398
    and l.night_id.nunique() == 168
    and p.eid.isin(l.eid).all()
)
c = read("cohorts")
assert (
    round(c.all_days.median(), 2) == 45.93 and round(c.single_days.median(), 2) == 12.02
)
assert sum(c.span_choice >= 0) == 99 and sum(c.stable & (c.span_choice >= 0)) == 17
v = read("visits")
assert (
    len(v) == 1167
    and (v.points > 3).sum() == 707
    and sum((v.fields == 1) & (v.points > 3)) == 558
    and v[v.span_h > 2].number.nunique() == 81
)
f = read("five")
assert [f.nights.sum(), f.extra_nights.sum(), f.one.sum()] == [54, 44, 37]
q = pd.read_csv(o / "fits.csv.gz")
r = q.query("mode=='all'").set_index("number").sort_index()
u = pd.read_csv(D / "census/all855.csv").set_index("number").sort_index()
np.testing.assert_allclose(r.P_h, u.P_h, rtol=1e-6)
assert (r.selected == u.stable).all() and r.ref_h.count() == 542
assert (
    r.selected.sum() == 86
    and r.match.sum() == 79
    and round(r[r.selected].chi2_red.median(), 2) == 1.59
)
assert (
    len(r[r.selected & (r.scaled_gap < 10)]) == 20
    and len(r[r.match & (r.scaled_gap < 10)]) == 18
)
assert len(q.query("mode=='empirical'")) == 855
assert read("response").N.sum() == 750
a = read("apertures")
b = a[a.status == "ok"]
assert (
    len(b) == l.limit.count()
    and (b.n > 100).all()
    and b.flux_closure.abs().max() < 1e-4
)
assert (b.error_ratio - 1).abs().median() < 1e-4 and b.signed_check.abs().median() < 0.1
assert (b.f5 > 5 * b.width).all()
t = read("profiles")
assert (
    len(t[t.kind == "archive"]) == 22
    and len(read("positions").member_hash.unique()) == 22
)
assert read("control").windows.iloc[:2].tolist() == [29770, 13592]
for name in ["fig5b", "depth", "offsets", "cadence", "reflection"]:
    for ext in ["pdf", "png"]:
        assert (o / "figures" / f"{name}.{ext}").stat().st_size > 3000
counts.update(
    standard=len(l),
    L2=int(l.detected.count()),
    L1=len(b),
    period_points=len(p),
    reference=int(r.ref_h.count()),
    stable=int(r.selected.sum()),
)
print(counts)
