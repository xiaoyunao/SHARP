"""Verify the candidate-only ABC release with the Python standard library."""

import csv, hashlib, statistics, sys
from pathlib import Path
from itertools import product

root = Path(sys.argv[1] if len(sys.argv) > 1 else ".")


def rows(name):
    with (root / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def add(a, k):
    return sum(int(r[k]) for r in a)


cols = [
    "A_reverse",
    "B_reverse_profile_reject",
    "C_reverse_profile_pass",
    "U_reverse_unresolved",
]


def abc(row):
    a, b, c, u = [int(row[k]) for k in cols]
    assert a == b + c + u and min(a, b, c, u) >= 0
    return a, b, c, u


def check():
    cover = rows("coverage")
    c = {r["night"]: r for r in cover}
    assert (
        len(cover) == len(c) == 168
        and sum(r["origin"] == "archive" for r in cover) == 166
    )
    assert (add(cover, "frames"), add(cover, "unique"), add(cover, "candidate")) == (
        53398,
        129041,
        9897,
    )
    assert (add(cover, "nested_R"), add(cover, "nested_N"), add(cover, "nested_X")) == (
        2897,
        6615,
        385,
    )
    assert (
        add(cover, "profile_frames"),
        add(cover, "reverse_detections"),
        add(cover, "reverse_visits"),
    ) == (4877, 8703, 8725)
    assert not add(cover, "pair_group_mismatch") and not add(cover, "mask_disagreement")
    assert sum(int(r["candidate"]) > 100 for r in cover) == 26
    assert statistics.median(int(r["candidate"]) for r in cover) == 41
    assert all(
        int(r["native"]) == int(r["unique"]) + int(r["ineligible_frame"]) for r in cover
    )
    (counts,) = rows("abc_counts")
    assert int(counts["candidates"]) == 9897 and abc(counts)[0] == 2897
    a, b, cpass, u = abc(counts)
    full, known = rows("overlap_audit")
    assert abc(full) == abc(counts) and abc(known) == (a - u, b, cpass, 0)
    for r in (full, known):
        assert sum(int(r[k]) for k in ["shape_only", "psf_only", "both"]) == b
        assert (
            int(r["quality_only"])
            <= int(r["quality_dependent"])
            <= int(r["shape_only"])
        )
        assert int(r["automatic"]) == sum(
            int(r["automatic_" + k]) for k in ["pass", "reject", "unresolved"]
        )
        table = {
            (i, j): int(r[f"shape_{i}_psf_{j}"])
            for i, j in product(["normal", "abnormal", "review"], repeat=2)
        }
        assert sum(table.values()) == abc(r)[0]
        assert sum(v for k, v in table.items() if "abnormal" in k) == b
        assert table["normal", "normal"] == cpass
    nights = rows("nightly")
    assert len(nights) == len(c) and {r["night"] for r in nights} == set(c)
    for r in nights:
        p = c[r["night"]]
        assert r["directory"] == p["directory"] and r["origin"] == p["origin"]
        assert (
            abc(r)[0]
            == int(p["nested_R"])
            <= int(r["candidates"])
            == int(p["candidate"])
        )
    assert all(add(nights, k) == int(counts[k]) for k in cols)
    assert add(nights, "automatic") == int(full["automatic"]) == 44
    for unit in ["catalog_detection", "psf_detection"]:
        assert add([r for r in rows("reasons") if r["unit"] == unit], "n") == 8703
    manifest = root / "SHA256SUMS"
    if manifest.exists():
        for line in manifest.read_text().splitlines():
            sha, name = line.split("  ", 1)
            assert hashlib.sha256((root / name).read_bytes()).hexdigest() == sha, name
    print("Verified ABC, unresolved outcomes, 168 nights, both vote sets and manifest.")


if __name__ == "__main__":
    check()
