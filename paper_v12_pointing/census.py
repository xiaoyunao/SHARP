"""Exact independent votes, disjoint cells and before/after scope invariants."""

from collections import Counter
from itertools import product
import csv, hashlib, json, os, sys
from pathlib import Path
import numpy as np
import pandas as pd
from graph import canonical, legacy, pernight, folder, REPLAY
from complete import targets, admitted
from heliolincrr.unknown_morphology import majority

SCOPE = "unidentified_before_screening"
HEAD = [
    "A_reverse",
    "B_reverse_profile_reject",
    "C_reverse_profile_pass",
    "U_reverse_unresolved",
]


def votes(v):
    # Quality flags return catalog_bad=True, invalid values and failed fits return None.
    # A separate early quality veto in the serial launcher is never used to truncate the sample.
    cat = majority([x["catalog_bad"] for x in v])
    psf = majority([x["psf_bad"] for x in v])
    physical = majority([None if x.get("quality_bad") else x["catalog_bad"] for x in v])
    quality = sum(bool(x.get("quality_bad")) for x in v)
    result = (
        "reject"
        if "abnormal" in (cat, psf)
        else "pass" if cat == psf == "normal" else "unknown"
    )
    quality_dependent = (
        result == "reject" and physical != "abnormal" and psf != "abnormal"
    )
    pure = quality_dependent and not any(
        x["catalog_bad"] and not x.get("quality_bad") for x in v
    )
    return dict(
        shape=cat,
        psf=psf,
        decision=result,
        flagged_epochs=quality,
        shape_without_flags=physical,
        quality_dependent=quality_dependent,
        quality_only=pure,
        shape_missing=sum(x["catalog_bad"] is None for x in v),
        psf_missing=sum(x["psf_bad"] is None for x in v),
    )


def abc(d):
    assert d.test.eq("R").all()
    c, p = d["shape"].eq("abnormal"), d.psf.eq("abnormal")
    reject = d.decision.eq("reject")
    ok = d.decision.eq("pass")
    unknown = d.decision.eq("unknown")
    assert ((c | p) == reject).all()
    assert ((d["shape"].eq("normal") & d.psf.eq("normal")) == ok).all()
    assert len(d) == reject.sum() + ok.sum() + unknown.sum()
    return dict(zip(HEAD, map(int, [len(d), reject.sum(), ok.sum(), unknown.sum()])))


def details(d, scope):
    c, p = d["shape"].eq("abnormal"), d.psf.eq("abnormal")
    result = dict(scope=scope, **abc(d))
    for key, mask in [
        ("shape_only", c & ~p),
        ("psf_only", p & ~c),
        ("both", c & p),
        ("any_flag", d.flagged_epochs > 0),
        ("quality_only", d.quality_only),
        ("quality_dependent", d.quality_dependent),
        ("shape_inconclusive", d["shape"] == "review"),
        ("psf_inconclusive", d.psf == "review"),
        ("automatic", d.automatic),
        ("automatic_pass", d.automatic & (d.decision == "pass")),
        ("automatic_reject", d.automatic & (d.decision == "reject")),
        ("automatic_unresolved", d.automatic & (d.decision == "unknown")),
    ]:
        result[key] = int(mask.sum())
    assert sum(result[k] for k in ["shape_only", "psf_only", "both"]) == result[HEAD[1]]
    for a, b in product(["normal", "abnormal", "review"], repeat=2):
        result["shape_" + a + "_psf_" + b] = int(
            ((d["shape"] == a) & (d.psf == b)).sum()
        )
    return result


def tally(vote):
    for prefix in ["catalog", "psf"]:
        name = prefix + "_bad"
        msg = vote.get("reason" if prefix == "catalog" else "psf_reason", "")
        if vote[name] is not None:
            if prefix == "catalog" and vote.get("quality_bad"):
                assert vote[name] and msg == "invalid_detection_flags"
                yield prefix, "quality_flag"
            else:
                if prefix == "catalog":
                    assert vote["local_reference_count"] >= 20
                    assert vote[name] == (
                        vote["fwhm_ratio"] > 1.5 and vote["class_ann"] < 0.1
                    )
                else:
                    assert (
                        vote["heldout_count"] >= 3
                        and 0.85 <= vote["heldout_width_median"] <= 1.15
                    )
                    assert vote[name] == (
                        vote["width_scale"] > 1.3 and vote["delta_chi2"] >= 9.0
                    )
                yield prefix, "anomaly" if vote[name] else "normal"
        else:
            assert msg
            # Fail explicitly on unknown IO errors instead of folding them into missing votes.
            reasons = {
                "invalid_shape_measurement": "invalid_shape",
                "insufficient_local_reference_stars": "too_few_local_stars",
                "missing_or_duplicate_objID": "id_not_unique",
                "Missing or duplicate objID": "id_not_unique",
                "Invalid detection flags": "quality_flag",
                "PSF fit failed or hit a bound": "failed_or_at_bound",
                "PSF template failed held-out-star validation": "heldout_failed",
                "Insufficient PSF references including held-out validation": "too_few_psf_stars",
                "Invalid reference-star flux": "invalid_training_flux",
                "Invalid 51x51 stamp": "invalid_stamp",
                "Source stamp crosses image edge": "edge",
                "Insufficient background pixels": "too_few_sky_pixels",
                "Invalid background noise": "invalid_sky_noise",
                "Invalid image gain": "invalid_gain",
            }
            yield prefix, reasons[msg.removeprefix("ValueError: ")]


def read_night(p, folder_votes):
    n = p.stem
    group = json.loads(p.read_text())
    cov = group["stats"].copy()
    geom = json.loads((Path("private/geometry") / p.name).read_text())
    a = geom["audit"]
    assert a["night"] == n and not a["pair_group_mismatch"]
    cov.update(
        mask_frames=a["mask_frames"],
        no_mask=a["mask_missing"],
        groups=a["groups_checked"],
        pair_group_mismatch=a["pair_group_mismatch"],
        mask_sha256=a["mask_sha256"],
    )
    assert cov["frames"] == cov["mask_frames"] + cov["no_mask"]
    for key, num in a["mask_reasons"].items():
        cov["mask_" + key] = num
    catalog = {}
    failures = Counter()
    inputs = hashlib.sha256()
    sample = admitted(group, geom)
    assert len(sample) == a.get("possible", 0) + a.get("likely", 0) - sum(
        not x["candidate"] and geom["votes"][x["hash"]]["test"] == "R"
        for x in group["links"]
    )
    need = targets(sample)
    for f, ids in sorted(need.items()):
        rec = json.loads((folder_votes / n / (f + ".json")).read_bytes())
        assert set(ids) <= set(rec["ids"])
        inputs.update(
            json.dumps(
                [
                    (Path(x["path"]).name, x["size"], x["mtime_ns"])
                    for x in rec["inputs"]
                ]
            ).encode()
        )
        for i in ids:
            v = rec["votes"][str(i)]
            assert v["objID"] == i
            catalog[f, i] = v
            failures.update(tally(v))
    cov["l1_l2_stat_sha256"] = inputs.hexdigest()
    cov["profile_frames"] = len(need)
    cov["reverse_detections"] = len(catalog)
    cov["reverse_visits"] = sum(len(x["seq"]) for x in sample)
    result = []
    for x in sample:
        pts = x["seq"]
        assert (
            canonical(n, cov["night"], pts) == x["hash"]
            and legacy(n, pts) == x["member_hash"]
        )
        r = geom["votes"][x["hash"]]
        vv = [catalog[f, i] for f, i in pts]
        for z, coord in zip(vv, x["coords"]):
            if "_pointing" in z:
                np.testing.assert_allclose(
                    np.asarray(z["_pointing"])[[3, 4, 5]],
                    np.asarray(coord)[[0, 1, 3]],
                    rtol=0,
                    atol=1.0e-6,
                )
        decisions = votes(vv)
        if n == "20260902" and x["linkage_id"] == 731:
            assert (
                x["member_hash"].startswith("654f61430582")
                and x["candidate"]
                and r["automatic"]
            )
            assert r["extra"] == 5 and [
                round(r[k], d)
                for k, d in [
                    ("correlation", 4),
                    ("pointing_arcsec", 3),
                    ("linear_arcsec", 3),
                ]
            ] == [-0.9848, 1.210, 8.756]
            assert decisions["shape"] == decisions["psf"] == "normal"
            print("Figure 8 verified", decisions)
        result.append(
            dict(
                directory=n,
                night=cov["night"],
                origin=cov["origin"],
                candidate=x["candidate"],
                linkage_id=x["linkage_id"],
                hash=x["hash"],
                member_hash=x["member_hash"],
                **decisions,
                **r
            )
        )
    assert len(result) == len(sample) and cov["unique"] == len(geom["votes"])
    assert all(x["candidate"] and x["test"] == "R" for x in result)
    return cov, result, failures


def crosscheck(df):
    # Historical IDs are only a cross-check. Do not use later processing states as a parent.
    old = pd.read_parquet(
        "private/annual_candidate_states.parquet",
        columns=["night", "linkage_id", "image_names", "objids", "science_link"],
    )
    sample = set()
    for r in old[old.science_link].itertuples():
        seq = [
            (s.replace(".fits", "_cat.fits"), int(i))
            for s, i in zip(r.image_names.split(";"), r.objids.split(";"))
        ]
        sample.add((str(r.night), int(r.linkage_id), legacy(str(r.night), seq)))
    nested = df[df.candidate]
    keys = set(zip(nested.directory, nested.linkage_id, nested.member_hash))
    assert len(sample) == 8032 and sample <= keys and len(keys - sample) == 1865
    assert len(set(n for n, i, h in keys - sample)) == 4
    v6 = pd.read_csv("private/v6.csv").query("kind=='archive'")
    c = nested.merge(v6, on="member_hash", validate="1:1", suffixes=("_now", "_old"))
    assert len(c) == len(v6) == 22 and c.automatic.all()
    if "decision" in c:
        print("earlier 22 matches", len(c), "both pass", sum(c.decision == "pass"))


def main(test):
    out = Path("private/trial" if test else "release")
    out.mkdir(exist_ok=True)
    cv = []
    rows = []
    issues = Counter()
    for p in sorted(Path("private/graph").glob("*.json")):
        if test and p.stem not in test:
            continue
        cov, rec, fail = read_night(p, Path(os.environ.get("VOTES", "private/votes")))
        cv.append(cov)
        rows.extend(rec)
        issues.update(fail)
        print("checked", p.stem, len(rec), flush=True)
    df = pd.DataFrame(rows)
    assert df.hash.is_unique and df.member_hash.is_unique
    if not test:
        assert len(cv) == 168 and len(df) == 2897 and df.candidate.all()
        assert df.automatic.sum() == 44
    df.to_parquet(
        "private/links_trial.parquet" if test else "private/links.parquet", index=False
    )
    coverage = pd.DataFrame(cv)
    for k in coverage:
        if k.startswith("mask_") and k not in ["mask_expected", "mask_sha256"]:
            coverage[k] = coverage[k].fillna(0).astype(int)
    evidence = pd.read_csv(
        "private/screening_input.csv", dtype={"directory": str, "night": str}
    )
    coverage = coverage.merge(
        evidence[
            [
                "directory",
                "night",
                "outside_only",
                "mixed_eligibility",
                "graph_input_sha256",
                "all_R",
                "all_N",
                "all_X",
                "nested_R",
                "nested_N",
                "nested_X",
            ]
        ],
        on=["directory", "night"],
        how="left",
        validate="1:1",
    )
    assert coverage.graph_input_sha256.notna().all()
    assert (
        coverage.outside_only + coverage.mixed_eligibility == coverage.ineligible_frame
    ).all()
    coverage.to_csv(out / "coverage.csv", index=False)
    nights = []
    for c in cv:
        d = df[df.directory == c["directory"]]
        nights.append(
            dict(
                night=c["night"],
                directory=c["directory"],
                origin=c["origin"],
                candidates=c["candidate"],
                **abc(d),
                automatic=int(d.automatic.sum())
            )
        )
    primary = abc(df)
    assert sum(c["nested_R"] for c in coverage.to_dict("records")) == len(df)
    assert all(sum(n[k] for n in nights) == primary[k] for k in HEAD)
    counts = [dict(scope=SCOPE, candidates=sum(c["candidate"] for c in cv), **primary)]
    audit = [
        details(df, SCOPE),
        details(df[df.decision != "unknown"], "reverse_with_determinate_profile"),
    ]
    reasons = [
        dict(unit=kind + "_detection", reason=name, n=k)
        for (kind, name), k in sorted(issues.items())
    ]
    for name, data in [
        ("abc_counts", counts),
        ("overlap_audit", audit),
        ("nightly", nights),
        ("reasons", reasons),
    ]:
        pd.DataFrame(data).to_csv(out / (name + ".csv"), index=False)
    print(counts, flush=True)
    print(audit[0], flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
