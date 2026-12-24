"""Re-evaluate the native equation on the entire eligible graph and record full precision."""

import sys, os, io, inspect, json, hashlib, gzip, traceback
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict, Counter
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.coordinates import angular_separation
from heliolincrr import pointing_check as pc
from graph import folder, pernight, data, ledger
from frozen.make_tracklet_linreproj import _header_mid_mjd


def instrument():
    # Keep branch decisions and input order unchanged. Capture the pre-rounding values.
    src = inspect.getsource(pc.check).replace(
        "    if span < 5:",
        """    result.update(star_rms=rms(a),extra_ids=q[use][n:,:2].astype(int).tolist(),
                  max_closure=float(max(closure[:n])), extra_wcs_dropped=int(sum(~use)))
    if span < 5:""",
    )
    ns = dict(vars(pc), round=lambda v, d: float(v))
    exec(src, ns)
    return ns["check"]


raw = instrument()


def verify(result):
    s = result["status"]
    if s not in ("possible", "likely", "no_signature"):
        assert result.get("span_px", 0) < 5
        return
    extra = result["extra"]
    rho = result["correlation"]
    eps = 4 if extra >= 5 and rho < -0.96 else 2.5
    threshold = max(eps, 0.28 * result["star_rms"])
    assert result["span_px"] >= 5 and result["reverse_limit_px"] == threshold
    r = rho <= -0.92 and result["reverse_rms_px"] <= threshold
    assert r == (s in ("possible", "likely"))
    strong = False
    if "pointing_train" in result:
        p, t = result["pointing_arcsec"], result["pointing_train"]
        assert extra >= 5 and result["extra_span_min"] >= 5
        strong = (
            p <= 2.5
            and t <= 2.5
            and result["linear_arcsec"] > 2 * p
            and result["linear_train"] > max(4, 2 * t)
        )
    assert strong == (s == "likely")


def predicate(names, values, model):
    a = model.evaluate(names, values)
    if a["status"] in ["mixed_fields", "missing_frames"]:
        return a
    idx = [model.index[f] for f in names]
    p = np.column_stack([idx, values])
    if not np.isfinite(model.meta[idx]).all():
        return dict(status="invalid_metadata")
    if not np.isfinite(p[:, :7]).all():
        return dict(status="nonfinite_centroid")
    try:
        rows, tree = model.groups[pc.field(names[0])]
        near = rows[tree.query_ball_point(p[len(p) // 2, 2:4], 55)]
        b = raw(p, model.meta, near)
    except (ValueError, np.linalg.LinAlgError, FloatingPointError):
        assert a["status"] == "insufficient"
        return dict(status="numerical_failure")
    assert a["status"] == b["status"]
    verify(b)
    if b["status"] == "insufficient":
        b["status"] = "span_below_5px" if "span_px" in b else "invalid_members"
    return b


def load(n, good, allpoints):
    d = folder(n) / "mask_gaia"
    log = (d / "mask_gaia.log").read_text(errors="ignore")
    manifests = {
        Path(x[-1]).name: x[0]
        for x in (y.split("\t") for y in log.splitlines())
        if len(x) >= 7 and x[1].isdigit()
    }
    frames = []
    meta = []
    obs = []
    centers = []
    dig = hashlib.sha256()
    points = {}
    key_count = Counter()
    byfile = defaultdict(set)
    for f, i in allpoints:
        byfile[f].add(i)
    for f in sorted(d.glob("OBJ_MP_*_cat.fits.gz")):
        content = f.read_bytes()
        dig.update(f.name.encode())
        dig.update(hashlib.sha256(content).digest())
        with fits.open(
            io.BytesIO(gzip.decompress(content)), character_as_bytes=True
        ) as hdus:
            header, t = hdus[1].header, hdus[1].data
            centers.append(
                (
                    _header_mid_mjd(header),
                    f.name,
                    header.get("CEN_RA", header["CRVAL1"]),
                    header.get("CEN_DEC", header["CRVAL2"]),
                )
            )
            if f.name not in good:
                continue
            if len(t):
                rows = np.column_stack([t[k] for k in pc.COLUMNS])
                for row in rows[np.isin(rows[:, 0], list(byfile[f.name]))]:
                    identity = f.name, int(row[0])
                    key_count[identity] += 1
                    points[identity] = row
                obs.append(np.column_stack([np.full(len(rows), len(frames)), rows]))
            frames.append(f.name)
            meta.append([header.get(k, np.nan) for k in pc.HEADER])
    assert len(points) == len(allpoints) and max(key_count.values(), default=0) <= 1
    assert len(frames) == len(set(frames))
    groups = []
    ra = []
    dec = []
    for mjd, f, r, d0 in sorted(centers):
        match = np.flatnonzero(
            np.rad2deg(
                angular_separation(
                    np.deg2rad(ra), np.deg2rad(dec), np.deg2rad(r), np.deg2rad(d0)
                )
            )
            < 0.5
        )
        if len(match):
            groups[match[0]].append(f)
        else:
            groups.append([f])
            ra.append(r)
            dec.append(d0)
    t = data(pernight(n)[0])
    mismatches = 0
    for g, i, j, f1, f2 in zip(
        *(t[k] for k in ["group", "exp_i", "exp_j", "file1", "file2"])
    ):
        if not (
            g < len(groups)
            and j < len(groups[g])
            and groups[g][i] == os.path.basename(f1)
            and groups[g][j] == os.path.basename(f2)
        ):
            mismatches += 1
    missing = set(good) - set(frames)
    reasons = Counter(manifests.get(f, "not_logged") for f in missing)
    return (
        frames,
        pc.Night(frames, np.array(meta), np.vstack(obs) if obs else np.empty((0, 8))),
        points,
        dict(
            mask_frames=len(frames),
            mask_missing=len(missing),
            mask_reasons=dict(reasons),
            mask_sha256=dig.hexdigest(),
            groups_checked=len(groups),
            pair_group_mismatch=mismatches,
        ),
    )


def night(job):
    n, eligible = job
    path = Path("private/geometry") / (n + ".json")
    try:
        if path.is_file():
            return json.loads(path.read_text())["audit"]
        group = json.loads((Path("private/graph") / (n + ".json")).read_text())
        links = group["links"]
        allpoints = {(f, i) for rec in links for f, i in rec["seq"]}
        frames, model, points, audit = load(n, eligible, allpoints)
        votes = {}
        counts = Counter()
        for rec in links:
            fs = [f for f, i in rec["seq"]]
            values = np.array([points[f, i] for f, i in rec["seq"]])
            delta = np.max(
                np.abs(values[:, [3, 4, 5]] - np.asarray(rec["coords"])[:, [0, 1, 3]])
            )
            assert delta < 1e-6, (delta, rec["linkage_id"])
            b = predicate(fs, values, model)
            b["automatic"] = b["status"] == "likely"
            b["test"] = (
                "R"
                if b["status"] in ("likely", "possible")
                else "N" if b["status"] == "no_signature" else "X"
            )
            counts[b["status"]] += 1
            votes[rec["hash"]] = b
            if n == "20260902" and rec["linkage_id"] == 731:
                assert (
                    rec["member_hash"].startswith("654f61430582")
                    and b["extra"] == 5
                    and b["automatic"]
                )
                assert [
                    round(b[k], d)
                    for k, d in [
                        ("correlation", 4),
                        ("pointing_arcsec", 3),
                        ("linear_arcsec", 3),
                    ]
                ] == [-0.9848, 1.210, 8.756]
                print("Figure 8", b, flush=True)
        audit.update(night=n, **counts)
        assert len(votes) == len(links)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(dict(frames=frames, audit=audit, votes=votes)))
        tmp.replace(path)
        return audit
    except Exception:
        return n, traceback.format_exc()[-850:]


if __name__ == "__main__":
    Path("private/geometry").mkdir(exist_ok=True)
    l = ledger()
    jobs = [
        (n, set(x.catalog))
        for n, x in l.groupby("night")
        if len(sys.argv) == 1 or n in sys.argv
    ]
    jobs.sort(key=lambda t: t[0] != "20260902")
    with ProcessPoolExecutor(int(os.environ.get("SLURM_CPUS_PER_TASK", 2))) as pool:
        results = []
        for r in pool.map(night, jobs):
            print(r, flush=True)
            results.append(r)
        assert all(isinstance(r, dict) for r in results)
