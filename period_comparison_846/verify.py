"""Portable release checks. Only standard-library Python and the public tables."""

from pathlib import Path
import csv, hashlib, math
from collections import Counter


def read(p):
    with Path(p).open(encoding="utf8") as stream:
        return list(csv.DictReader(stream))


def h(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def ok(r, k):
    return r[k] == "True"


def ids(rows):
    a = {int(r["number"]): r for r in rows}
    assert len(a) == len(rows)
    return a


def bar(s):
    return set(map(int, filter(None, s.split("|"))))


def check():
    rows = read("model_results.csv")
    a, b, c = [ids([r for r in rows if r["model"] == m]) for m in "ABC"]
    assert len(rows) == 2538 and a.keys() == b.keys() == c.keys() and len(a) == 846
    assert sum(int(r["points"]) for r in a.values()) == 51753
    tab = ids(read("paired_transitions.csv"))
    assert tab.keys() == a.keys()
    ref = Path("../paper_v9_gaia/tables/after_references.csv")
    if ref.exists():
        assert (
            h(ref)
            == dict(
                (s.split()[1], s.split()[0])
                for s in Path("input_hashes.sha256").read_text().splitlines()
            )[ref.name]
        )
        frozen = ids(read(ref))
        assert frozen.keys() == a.keys()
        for k, r in frozen.items():
            assert all(
                a[k][col] == r[col] for col in ["points", "nights", "ref_source"]
            )
            assert ok(a[k], "common") == ok(r, "selected") and math.isclose(
                float(a[k]["P_h"]), float(r["P_h"]), rel_tol=1e-6
            )
    sets = {"A": a, "B": b, "C": c}
    for m, z in sets.items():
        for k, r in z.items():
            assert r["number"] == str(k) and r["series"] == "native"
            assert all(
                r[j] == a[k][j]
                for j in ["points", "nights", "ref_h", "reference_status", "ref_source"]
            )
            assert ok(r, "common") == (r["fail"] == "pass") == ok(tab[k], m + "_common")
            mat = "no_reference"
            if r["ref_h"]:
                v = float(r["P_h"]) / float(r["ref_h"])
                mat = (
                    "direct"
                    if abs(v - 1) <= 0.01
                    else "doubled" if abs(2 * v - 1) <= 0.01 else "disagree"
                )
            assert mat == r["match"] and ok(r, "recovered") == (
                ok(r, "common") and mat in ["direct", "doubled"]
            )
            if ok(r, "common"):
                assert (
                    float(r["family_fraction"]) >= 0.9
                    and float(r["cv_ratio"]) <= 0.6
                    and float(r["delta_bic_next"]) >= 10
                    and float(r["delta_bic_null"]) > 25
                )
                assert (
                    float(r["amplitude_mag"]) > 3 * float(r["rms_mag"])
                    and float(r["aperture_fractional_difference"]) <= 0.2
                )
                assert float(r["phase_gap"]) < 0.2 and not ok(r, "edge")
                assert float(r["half_delta"]) > 10 and float(r["plus_day_delta"]) > 10
                if float(r["P_h"]) < 24:
                    assert float(r["minus_day_delta"]) > 10
            if m == "A":
                assert not r["blind_ratio"] and not r["absolute_ratio"]
            else:
                assert ok(r, "predictive") == (
                    ok(r, "common") and float(r["blind_ratio"]) < 1
                )
                assert ok(r, "exploratory") == (
                    r["fail"] == "conditional" and float(r["blind_ratio"]) < 1
                )
                if r["blind_ratio"]:
                    assert float(r["blind_folds"]) == int(r["nights"])
            if m == "C":
                assert (
                    -0.25 <= float(r["G"]) <= 1
                    and float(r["chi2"]) <= float(b[k]["chi2"]) + 1e-4
                )
                assert (
                    float(r["bic_null"]) - math.log(int(r["points"]))
                    <= float(b[k]["bic_null"]) + 1e-4
                )
    rec = read("recovery.csv")
    assert len(rec) == 42
    for r in rec:
        g = r["reference_group"]
        z = sets[r["model"]]

        def group(u):
            p = float(u["ref_h"] or 0)
            return {
                "all": True,
                "adopted": p > 0,
                "unadopted": not p,
                "le12": 0 < p <= 12,
                "12to24": 12 < p <= 24,
                "gt24": p > 24,
            }[g]

        keys = {k for k, u in z.items() if group(u)}
        keep = {k for k in keys if ok(z[k], r["selection"])}
        base = {k for k in keys if ok(a[k], "common")}
        new = {k for k in keep if z[k]["match"] in ["direct", "doubled"]}
        old = {k for k in keys if ok(a[k], "recovered")}
        fail = {k for k in keep if z[k]["match"] == "disagree"}
        for col, s in dict(
            denominator=keys,
            accepted=keep,
            retained=keep & base,
            added=keep - base,
            lost=base - keep,
            recovered=new,
            mismatch=fail,
            gain=new - old,
            loss=old - new,
        ).items():
            assert int(r[col]) == len(s)
            if col + "_ids" in r:
                assert bar(r[col + "_ids"]) == s
        for lab in ("direct", "doubled"):
            assert int(r[lab]) == sum(z[k]["match"] == lab for k in keep)
    assert [int(x["recovered"]) for x in rec[:6]] == [80, 80, 74, 6, 0, 0]
    five = {80605, 104179, 159781, 190434, 194592}
    focus = read("five_targets.csv")
    assert (
        len(focus) == 30
        and len({(r["number"], r["series"], r["model"]) for r in focus}) == 30
    )
    assert {int(r["number"]) for r in focus} == five and sum(
        int(a[k]["points"]) for k in five
    ) == 335
    for r in focus:
        k = int(r["number"])
        assert r["points"] == a[k]["points"] and r["nights"] == a[k]["nights"]
        if r["series"] == "native":
            assert r["P_h"] == sets[r["model"]][k]["P_h"]
    cand = ids(read("candidates.csv"))
    assert set(cand) == {
        k
        for k in a
        if k not in five
        and not a[k]["ref_h"]
        and not ok(a[k], "common")
        and any(ok(z[k], g) for z in [b, c] for g in ["common", "exploratory"])
    }
    top = {k for k, r in cand.items() if r["tier"] == "priority"}
    assert top == {5785, 68351, 92554}
    for k in top:
        assert all(
            ok(z[k], "predictive") and float(z[k]["same_fraction"]) == 1 for z in [b, c]
        )
        assert float(cand[k]["BC_delta_T"]) <= 0.25 and not any(
            ok(cand[k], m + "_flag") for m in "BC"
        )
    if Path("SHA256SUMS").exists():
        for line in Path("SHA256SUMS").read_text().splitlines():
            v, p = line.split("  ", 1)
            assert h(p) == v, p
    print(
        "Verified 846 IDs, 51,753 points, 2,538 native solutions, five paired cases, 42 denominators and all candidate tiers."
    )


if __name__ == "__main__":
    check()
