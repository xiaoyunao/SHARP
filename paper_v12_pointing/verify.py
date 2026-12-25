"""Independent release check, using only the Python standard library."""

import csv, hashlib, sys, statistics
from pathlib import Path

root = Path(sys.argv[1] if len(sys.argv) > 1 else ".")


def rows(name):
    with (root / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def N(row, k):
    return int(row[k])


def totals(t):
    return (
        sum(N(t, "R_" + k) for k in ("reject", "pass", "unknown")),
        N(t, "R_reject"),
        N(t, "R_pass"),
        N(t, "N_reject"),
    )


cols = "A_reverse B_reverse_profile_reject C_reverse_profile_pass D_no_reverse_profile_reject".split()


def four(row):
    return tuple(N(row, k) for k in cols)


def add(a, k):
    return sum(N(row, k) for row in a)


def check():
    c = rows("coverage")
    assert len(c) == len(set(r["night"] for r in c)) == 168
    assert (
        add(c, "frames") == 53398
        and add(c, "unique") == 129041
        and add(c, "candidate") == 9897
    )
    assert sum(r["origin"] == "archive" for r in c) == 166
    assert (add(c, "all_R"), add(c, "nested_R")) == (4572, 2897)
    assert (add(c, "all_N"), add(c, "nested_N")) == (119655, 6615)
    assert add(c, "unique_points") == 436772 and add(c, "profile_frames") == 41370
    assert not add(c, "pair_group_mismatch") and not add(c, "mask_disagreement")
    assert all(N(r, "native") == N(r, "unique") + N(r, "ineligible_frame") for r in c)
    assert sum(N(r, "candidate") > 100 for r in c) == 26
    assert statistics.median(N(r, "candidate") for r in c) == 41
    a = {r["scope"]: r for r in rows("overlap_audit")}
    f = {r["scope"]: r for r in rows("four_counts")}
    assert set(a) == set(f) and len(a) == 6
    cells = [g + "_" + s for g in "RNX" for s in ("reject", "pass", "unknown")]
    y = rows("nightly")
    assert len(y) == 336
    for label, t in a.items():
        assert N(t, "parent") == sum(N(t, k) for k in cells)
        assert four(f[label]) == totals(t)
        for g in "RNX":
            assert N(t, g + "_reject") == sum(
                N(t, g + "_" + v) for v in ("shape_only", "psf_only", "both")
            )
        if label.endswith("_joint"):
            assert N(t, "joint") == N(t, "parent") == N(a[label[:-6]], "joint")
            assert all(
                N(t, k) == N(a[label[:-6]], k)
                for k in cells
                if not k.startswith("X") and "unknown" not in k
            )
            continue
        sub = label.removesuffix("_archived_only")
        z = [
            r
            for r in y
            if r["scope"] == sub and (sub == label or r["origin"] == "archive")
        ]
        assert (
            len(z) == len(set(r["night"] for r in z)) == (168 if sub == label else 166)
        )
        assert all(
            totals(r) == four(r) and sum(N(r, k) for k in cells) == N(r, "parent")
            for r in z
        )
        assert all(add(z, k) == N(t, k) for k in cells + ["parent", "automatic"])
        for q in z:
            p = next(r for r in c if r["night"] == q["night"])
            prefix = "all_" if sub == "all_eligible" else "nested_"
            for code in "RNX":
                assert N(p, prefix + code) == sum(
                    N(q, code + "_" + x) for x in ["reject", "pass", "unknown"]
                )
            assert N(q, "parent") == N(
                p, "unique" if label.startswith("all_") else "candidate"
            )
            assert all(
                N(q, k)
                <= N(
                    next(
                        r
                        for r in y
                        if r["scope"] == "all_eligible" and r["night"] == q["night"]
                    ),
                    k,
                )
                for k in cells
            )
    for unit in ["catalog_detection", "psf_detection"]:
        assert add([r for r in rows("reasons") if r["unit"] == unit], "n") == 436772
    manifest = root / "SHA256SUMS"
    if manifest.exists():
        for line in manifest.read_text().splitlines():
            sha, name = line.split("  ", 1)
            assert hashlib.sha256((root / name).read_bytes()).hexdigest() == sha, name
    print(
        "Verified both parents, nightly sums, joint subsets, unions, profile attempts and released hashes."
    )


if __name__ == "__main__":
    check()
