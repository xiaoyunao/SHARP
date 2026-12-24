"""Rebuild graph membership and the pre-screen population from night products."""

from inventory import root, base, files, ledger, data
from pathlib import Path
import os, sys, json, hashlib, traceback
from collections import defaultdict, Counter
import numpy as np
from astropy.table import Table
from concurrent.futures import ProcessPoolExecutor
import run_linear_links_from_tracklets as native

REPLAY = {"20260414", "20260605"}


def digest(x):
    return hashlib.sha256(x.encode()).hexdigest()


def canonical(n, phys, seq):
    return digest(
        json.dumps([phys, [(n, f, i) for f, i in seq]], separators=(",", ":"))
    )


def legacy(n, seq):
    return digest(n + "|" + "|".join(sorted(f + ":" + str(i) for f, i in seq)))


def folder(n):
    return (Path("private/replay") if n in REPLAY else root) / n


def pernight(n):
    return [folder(n) / p.relative_to(root / n) for p in files(n)]


def parse(x):
    f, i = x.rsplit(":", 1)
    return f, int(i)


def counts(o):
    return {
        int(i): (bool(f), bool(g))
        for i, f, g in zip(o["linkage_id"], o["fit_ok"], o["is_good"])
    }


def check_replay():
    n = "20260404"
    for p in files(n):
        a = data(p)
        b = data(Path("private/replay") / p.relative_to(root))
        assert len(a) == len(b), (p, len(a), len(b))
        for c in a.names:
            x, y = a[c], b[c]
            if p.name == "orbit_links.fits" and c not in [
                "linkage_id",
                "fit_ok",
                "is_good",
                "n_obs",
                "n_tracklets",
            ]:
                continue
            if c in ["file1", "file2"]:
                x, y = ([os.path.basename(f) for f in v] for v in [x, y])
            if np.asarray(x).dtype.kind == "f":
                np.testing.assert_allclose(
                    x, y, rtol=0, atol=1.0e-12, err_msg=p.name + c
                )
            else:
                np.testing.assert_equal(x, y, err_msg=p.name + c)
        print("identical graph or orbit decision", p.name, len(a))


def mask_keys(n):
    p = base(n) / n / "L4" / f"{n}_matched_asteroids_mask15.fits"
    if not p.exists():
        return None
    t = data(p)
    return set(zip(map(os.path.basename, t["source_file"]), map(int, t["objID"])))


def load(n, phys, eligible):
    t, m, l, e, o = pernight(n)
    steps = dict(
        directory=n,
        night=phys,
        frames=len(eligible),
        origin="replay" if n in REPLAY else "archive",
    )
    info = folder(n)
    trlog = (t.parent / "make_tracklet.log").read_text(errors="replace")
    gate = (info / "mask_gaia/mask_gaia.log").read_text(errors="replace")
    assert (
        "vmin=3.0 vmax=63.0 r_static=2.0 min_repeat=2" in trlog
        and "match_arcsec=1.5" in gate
    )
    assert "Flag==0=True" in gate and "Mag_PSF<=21.0" in gate
    conf = json.loads((l.parent / "rr_summary.json").read_text())
    assert list(sorted(conf["params"].values())) == [5.0, 10.0]
    tab = Table.read(t)
    mem, links, edges, orb = map(data, (m, l, e, o))
    nos = counts(orb)
    assert len(links) == len(orb) == len(nos) == conf["outputs"]["n_links"]
    paths = defaultdict(list)
    for lid, i in zip(mem["linkage_id"], mem["tracklet_id"]):
        paths[int(lid)].append(str(i))
    assert all(
        len(paths[int(i)]) == z
        for i, z in zip(links["linkage_id"], links["n_tracklets"])
    )
    assert set(paths) == set(nos)
    steps.update(
        pairs=len(tab), edges=len(edges), member_rows=len(mem), native=len(links)
    )
    points = {}
    keys = set()
    if len(tab):
        assert np.all((tab["v_arcsec_hr"] >= 3) & (tab["v_arcsec_hr"] <= 63))
        assert np.all(np.abs(tab["dmag"]) <= 1)
        assert np.all(tab["exp_j"] == tab["exp_i"] + 1)
        assert np.all(tab["mjd2"] > tab["mjd1"])
        np.testing.assert_allclose(
            tab["mag_psf2"] - tab["mag_psf1"], tab["dmag"], rtol=0, atol=1.0e-6
        )
        rows = native.prepare_tracklet_rows(tab)
        byid = {r["tracklet_id"]: r for r in rows}
        assert len(byid) == len(rows)
        out, inc, ed = native.build_edges(rows, 5.0, 10.0, True)
        assert len(ed) == len(edges)
        for col, values in zip(edges.names, zip(*ed)):
            if col in ["speed_diff_arcsec_per_hour", "direction_diff_deg"]:
                np.testing.assert_allclose(edges[col], values, rtol=0, atol=1.0e-12)
            else:
                np.testing.assert_array_equal(edges[col], values)
        assert [
            tuple(rows[i]["tracklet_id"] for i in p)
            for p in native.enumerate_maximal_paths(rows, out, inc)
        ] == [tuple(paths[i]) for i in sorted(paths)]
        for tag in ("1", "2"):
            for f, i, ra, de, mj, mag in zip(
                *(
                    tab[x + tag]
                    for x in ["file", "objID", "ra", "dec", "mjd", "mag_psf"]
                )
            ):
                key = os.path.basename(f), int(i)
                val = (float(ra), float(de), float(mj), float(mag))
                assert points.setdefault(key, val) == val
        keys = {x for x in points if x[0] in eligible}
    else:
        assert not paths and len(edges) == 0
    historical = None
    if n not in REPLAY:
        snap = json.loads(
            (info / "analysis" / f"{n}_single_night_summary.json").read_text()
        )
        assert snap["paths"]["matched_asteroids"].endswith("_mask15.fits")
        assert snap["counts"]["links_total"] == len(links)
        q = snap["unknown_fit_ok_catalog"]
        historical = {int(x["linkage_id"]): x for x in q["rows"]}
        assert len(historical) == q["count"]
        steps.update(
            summary_candidates=len(historical),
            mask_expected=snap["counts"]["matched_detections_total"],
        )
    mask = mask_keys(n)
    if mask is None and paths and historical is None:
        raise ValueError("missing replay mask")
    records = {}
    drops = []
    sub = Counter()
    for lid, ls in paths.items():
        rr = [byid[i] for i in ls]
        assert all(i["end_key"] == j["start_key"] for i, j in zip(rr, rr[1:]))
        seq = tuple(map(parse, [rr[0]["start_key"]] + [x["end_key"] for x in rr]))
        assert len(seq) >= 3 and len(set(f for f, i in seq)) == len(seq)
        ok, good = nos[lid]
        known = sum(x in mask for x in seq) if mask is not None else None
        recovered = (ok and known == 0) if known is not None else None
        candidate = lid in historical if historical is not None else recovered
        assert not candidate or ok
        if historical and candidate:
            h = historical[lid]
            assert h["tracklet_ids"].split(";") == ls
            assert list(map(int, h["objids"].split(";"))) == [i for f, i in seq]
            assert [
                s.replace(".fits", "_cat.fits") for s in h["image_names"].split(";")
            ] == [f for f, i in seq]
        if any(k not in keys for k in seq):
            sub["ineligible_frame"] += 1
            sub["excluded_candidate"] += int(candidate)
            drops.append((lid, ls, seq, ok, candidate))
            continue
        if seq in records:
            assert records[seq]["candidate"] == candidate
            records[seq]["aliases"].append(lid)
            sub["duplicates"] += 1
            continue
        sub["mask_disagreement"] += int(
            recovered is not None and recovered != candidate
        )
        sub["missing_mask"] += int(mask is None)
        sub["orbit_no_fit"] += int(not ok)
        sub["fit_not_good"] += int(ok and not good)
        sub["candidate"] += int(candidate)
        records[seq] = dict(
            linkage_id=lid,
            aliases=[],
            tracklets=ls,
            seq=seq,
            hash=canonical(n, phys, seq),
            member_hash=legacy(n, seq),
            fit_ok=ok,
            is_good=good,
            known_members=known,
            candidate=candidate,
            mask_reconstructed=recovered,
            coords=[points[k] for k in seq],
        )
    for seq in records:
        for k in range(3, len(seq)):
            for i in range(len(seq) - k + 1):
                sub["subpaths"] += int(seq[i : i + k] in records)
    hits = Counter(x for s in records for x in s)
    steps.update(
        unique=len(records),
        shared_detections=sum(v > 1 for v in hits.values()),
        unique_points=len(hits),
        branches=sum(any(hits[x] > 1 for x in seq) for seq in records),
    )
    for (
        key
    ) in "ineligible_frame excluded_candidate duplicates subpaths orbit_no_fit fit_not_good candidate missing_mask mask_disagreement".split():
        steps[key] = sub[key]
    assert (
        steps["native"] == steps["unique"] + sub["ineligible_frame"] + sub["duplicates"]
    )
    assert not sub["subpaths"]
    return dict(stats=steps, links=list(records.values()), exclusions=drops)


def run(args):
    n, phys, eligible = args
    dst = Path("private/graph") / (n + ".json")
    try:
        if not dst.exists():
            r = load(n, phys, eligible)
            tmp = dst.with_suffix(".tmp")
            tmp.write_text(json.dumps(r))
            tmp.replace(dst)
        return json.loads(dst.read_text())["stats"]
    except Exception:
        return (n, traceback.format_exc()[-1150:])


if __name__ == "__main__":
    Path("private/graph").mkdir(exist_ok=True)
    if "check" in sys.argv:
        check_replay()
        sys.exit()
    l = ledger()
    assert l.groupby("night").phys.nunique().max() == 1
    args = [
        (n, a.phys.iloc[0], set(a.catalog))
        for n, a in l.groupby("night")
        if len(sys.argv) == 1 or n in sys.argv
    ]
    results = []
    with ProcessPoolExecutor(int(os.getenv("SLURM_CPUS_PER_TASK", 2))) as pool:
        for x in pool.map(run, args):
            print(x)
            results.append(x)
    assert all(isinstance(x, dict) for x in results)
