"""Full-field three-visit factorial test. Station scratch only. No workflow launchers."""

from time import perf_counter
from pathlib import Path
import sys
from collections import Counter
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.table import vstack
import make_tracklet_linreproj as tr
import run_linear_links_from_tracklets as lin
from station import MASK


def build(tabs, names, times):
    pairs = []
    for j in range(2):
        a = tr.pair_two_exposures(
            tabs[j], tabs[j + 1], 1.0, 63.0, 1.0, *names[j : j + 2], *times[j : j + 2]
        )
        if a is not None:
            pairs.append(a)
    if not pairs:
        return []
    a = vstack(pairs)
    a["tracklet_id"] = np.arange(len(a))
    rows = lin.prepare_tracklet_rows(a)
    for r, v in zip(rows, a["v_arcsec_hr"]):
        r["spherical"] = v
    return rows


def chains(rows, minimum):
    rows = [r for r in rows if r["spherical"] >= minimum]
    if len(rows) > 100000:
        return [], True
    out, inc, _ = lin.build_edges(rows, 5.0, 10.0, True)
    paths = lin.enumerate_maximal_paths(rows, out, inc)

    def oid(k):
        return int(k.rsplit(":", 1)[1])

    return [
        (oid(rows[i]["start_key"]), oid(rows[i]["end_key"]), oid(rows[j]["end_key"]))
        for i, j in paths
    ], False


def main():
    fields = pd.read_csv("draw.csv", dtype={"night": str})
    truth = pd.read_csv("truth.csv", dtype={"night": str})
    labels = pd.read_csv("lookup.csv.gz", dtype={"night": str})
    byfile = {
        k: dict(zip(w.oid, w.label))
        for k, w in labels.groupby(["night", "source_file"])
    }
    scores = []
    costs = []
    errors = []
    for ix, f in enumerate(fields.itertuples(index=False)):
        if ix >= int(sys.argv[1]):
            break
        names = [f.f0, f.f1, f.f2]
        files = [MASK / f.night / "mask_gaia" / s for s in names]
        if not all(p.is_file() for p in files):
            errors.append(dict(field=ix, reason="missing_mask"))
            continue
        v = truth[(truth.night == f.night) & (truth.f0 == f.f0)]
        maps = []
        for s in names:
            maps.append(byfile.get((f.night, s), {}))
        times = [tr._header_mid_mjd(fits.getheader(p, 1)) for p in files]
        raw = [tr.read_l2_catalog(p) for p in files]
        edge = [tr.filter_edge_shell_artifacts(t) for t in raw]
        ref = int(np.argmax([len(t) for t in edge]))

        def members(tabs):
            return [set(t["objID"]) for t in tabs]

        original = members(raw)
        filtered = members(edge)

        def present(keys, sets):
            return all(k in s for k, s in zip(keys, sets))

        nearest = {}
        if len(edge[ref]):
            refcat = SkyCoord(edge[ref]["RA"], edge[ref]["DEC"], unit="deg")
            for j in range(3):
                if j == ref or not len(edge[j]):
                    continue
                sky = SkyCoord(edge[j]["RA"], edge[j]["DEC"], unit="deg")
                idx, sep, _ = sky.match_to_catalog_sky(refcat)
                for oid, rid, dist in zip(
                    edge[j]["objID"], edge[ref]["objID"][idx], sep.arcsec
                ):
                    nearest[j, int(oid)] = (int(rid), dist)
        for radius in (2, 1, 0):
            start = perf_counter()
            t = (
                tr.remove_static_sources(edge, r_arcsec=radius, min_repeat=2)
                if radius
                else edge
            )
            passed = members(t)
            obs = build(t, names, times)
            prep = perf_counter() - start
            shifted = list(t)
            shifted[1] = t[1].copy()
            shifted[1]["DEC"] += 120 / 3600
            null = build(shifted, names, times)
            for speed in (3, 1):
                start = perf_counter()
                links, cap = chains(obs, speed)
                seconds = perf_counter() - start + prep
                blank, _ = chains(null, speed)
                counts = Counter()
                pure = []
                for lk in links:
                    obj = [m.get(k) for m, k in zip(maps, lk)]
                    if -1 in obj:
                        counts["ambiguous"] += 1
                    elif len(set(obj) - {None}) > 1:
                        counts["mixed"] += 1
                    elif None in obj:
                        counts["incomplete"] += 1
                    else:
                        pure.append(obj[0])
                        counts["pure"] += 1
                costs.append(
                    dict(
                        field=ix,
                        radius=radius,
                        speed=speed,
                        n_raw=sum(map(len, raw)),
                        ref=ref,
                        n_after=sum(map(len, t)),
                        cap=cap,
                        total=len(links),
                        shifted=len(blank),
                        duplicates=len(pure) - len(set(pure)),
                        seconds=seconds,
                        **{
                            k: counts[k]
                            for k in ["pure", "mixed", "ambiguous", "incomplete"]
                        }
                    )
                )
                pairs = {
                    (r["start_key"], r["end_key"])
                    for r in obs
                    if r["spherical"] >= speed
                }
                for row in v.itertuples():
                    keys = (row.o0, row.o1, row.o2)
                    sk = [s + ":" + str(k) for s, k in zip(names, keys)]
                    in_pair = all(x in pairs for x in zip(sk, sk[1:]))
                    mapped = [m.get(k) for m, k in zip(maps, keys)]
                    reason = next(
                        k
                        for k, b in [
                            ("not_in_masked_catalog", not present(keys, original)),
                            ("edge", not present(keys, filtered)),
                            ("stationary", not present(keys, passed)),
                            ("cap", cap),
                            ("pair", not in_pair),
                            ("linear", keys not in links),
                            (
                                "identity",
                                -1 in mapped or len(set(mapped)) != 1 or None in mapped,
                            ),
                            ("recovered", True),
                        ]
                        if b
                    )
                    hits = [
                        nearest.get((j, k), (None, np.inf))
                        for j, k in enumerate(keys)
                        if j != ref
                    ]
                    near = min([b for a, b in hits])
                    own = min([b for a, b in hits if a == keys[ref]], default=np.inf)
                    scores.append(
                        dict(
                            field=ix,
                            sid=row.sid,
                            radius=radius,
                            speed=speed,
                            stage=reason,
                            nearest=near,
                            self_distance=own,
                        )
                    )
        if ix % 30 == 0:
            print(ix, len(scores), flush=True)
    pd.DataFrame(scores).to_csv("stages.csv.gz", index=False)
    pd.DataFrame(costs).to_csv("costs.csv", index=False)
    pd.DataFrame(errors, columns=["field", "reason"]).to_csv("missing.csv", index=False)


if __name__ == "__main__":
    main()
