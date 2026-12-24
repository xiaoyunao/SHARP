"""Audit the parents and geometry without consulting any downstream vote."""

from pathlib import Path
import pandas as pd, numpy as np
import hashlib, json, sys, os
from collections import Counter
from graph import folder, pernight, REPLAY, check_replay
from census import crosscheck
from inventory import ledger, base


def block_hash(paths):
    h = hashlib.sha256()
    for p in paths:
        h.update(p.name.encode())
        if p.is_file():
            h.update(hashlib.sha256(p.read_bytes()).digest())
        else:
            h.update(b"absent")
    return h.hexdigest()


def main():
    check_replay()
    c = []
    items = []
    v9 = set(
        pd.read_csv("private/archived_runs.csv")
        .query("range3_63==True")
        .night.astype(str)
    )
    assert len(v9) == 166
    l = ledger()
    assert len(l) == 53398
    for n, a in l.groupby("night"):
        rec = json.loads(Path("private/graph", n + ".json").read_text())
        geo = json.loads(Path("private/geometry", n + ".json").read_text())
        assert (n in v9) == (n not in REPLAY)
        st = rec["stats"].copy()
        d = geo["audit"]
        assert len(a) == d["mask_frames"] + d["mask_missing"]
        assert d["mask_missing"] == d["mask_reasons"].get(
            "rejected_high_residual", 0
        ), d
        assert d["pair_group_mismatch"] == 0
        assert st["missing_mask"] == st["mask_disagreement"] == 0
        assert not st["duplicates"] and not st["subpaths"]
        assert st["unique"] + len(rec["exclusions"]) == st["native"]
        assert st["candidate"] + st["excluded_candidate"] == st.get(
            "summary_candidates", 0
        )
        st["mask_frames"] = d["mask_frames"]
        st["over_residual_limit"] = d["mask_missing"]
        st["pairs_grouped_correctly"] = st["pairs"] - d["pair_group_mismatch"]
        st["mask_sha256"] = d["mask_sha256"]
        g = folder(n)
        paths = (
            *pernight(n),
            g / "mask_gaia/mask_gaia.log",
            g / "tracklets_linreproj/make_tracklet.log",
            g / "rr_links/rr_summary.json",
            g / "rr_links/orbit_confirm/provenance.txt",
            g / "analysis" / f"{n}_single_night_summary.json",
            base(n) / n / "L4" / f"{n}_matched_asteroids_mask15.fits",
        )
        st["graph_input_sha256"] = block_hash(paths)
        eligible = set(a.catalog)
        st["outside_only"] = sum(
            all(f not in eligible for f, i in seq)
            for lid, ls, seq, ok, unk in rec["exclusions"]
        )
        st["mixed_eligibility"] = len(rec["exclusions"]) - st["outside_only"]
        counts = Counter()
        for x in rec["links"]:
            b = geo["votes"][x["hash"]]
            counts["all_" + b["test"]] += 1
            counts["all_automatic"] += int(b["automatic"])
            if x["candidate"]:
                counts["nested_" + b["test"]] += 1
                counts["nested_automatic"] += int(b["automatic"])
            items.append(
                dict(
                    directory=n,
                    linkage_id=x["linkage_id"],
                    member_hash=x["member_hash"],
                    candidate=x["candidate"],
                    automatic=b["automatic"],
                    test=b["test"],
                    status=b["status"],
                )
            )
        for key in ["all", "nested"]:
            for z in ["R", "N", "X", "automatic"]:
                st[key + "_" + z] = counts[key + "_" + z]
        assert sum(st["all_" + x] for x in "RNX") == st["unique"]
        assert sum(st["nested_" + x] for x in "RNX") == st["candidate"]
        c.append(st)
    x = pd.DataFrame(items)
    assert x.member_hash.is_unique
    # Use the original selected IDs only after the independent reduction.
    old = pd.read_csv("private/v6.csv").query("kind=='archive'")
    assert len(old) == 22
    before = x[x.member_hash.isin(old.member_hash)]
    print("v6 overlap", len(before), before.automatic.sum(), before.candidate.sum())
    print(x.status.value_counts(), x[x.candidate].status.value_counts())
    df = pd.DataFrame(c)
    print(df.sum(numeric_only=True))
    print(
        df.candidate.quantile([0.5, 0.9, 0.95, 0.99, 1]),
        sum(df.candidate > 100),
        sum(df.candidate == 0),
    )
    df.to_csv("private/screening_input.csv", index=False)
    crosscheck(x)


if __name__ == "__main__":
    main()
