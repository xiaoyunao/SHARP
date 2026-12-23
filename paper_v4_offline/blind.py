import csv, sys, os, json, gzip, io, traceback
from pathlib import Path
import numpy as np
from collections import defaultdict, Counter
from concurrent.futures import ProcessPoolExecutor
from astropy.table import Table, vstack
from astropy.io import fits
from astropy.coordinates import angular_separation
from heliolincrr import (
    make_tracklet_linreproj as tr,
    run_linear_links_from_tracklets as lin,
)
from heliolincrr.catalog_quality import clean_flags

root = Path(os.environ["P"])
base = Path(os.environ["ARCH"])
ledger = defaultdict(list)
for r in csv.DictReader(open("private/ledger.csv")):
    ledger[str(int(float(r["noon_night"])))].append(
        (float(r["mid"]), r["night"], r["file_name"].split(".fits")[0] + "_cat.fits.gz")
    )
block = defaultdict(set)
for n, f, i in csv.reader(open("private/block.csv")):
    block[n, f].add(int(i))


def path(n):
    return base / ("2025" if n.startswith("2025") else "") / n


def audit(n):
    counts = {}
    for k in set(k for _, k, _ in ledger[n]):
        log = root / "data/heliolincrr" / k / "mask_gaia/mask_gaia.log"
        if log.exists():
            for line in log.read_text().splitlines():
                row = line.split("\t")
                if len(row) >= 7 and row[2].isdigit():
                    counts[k, Path(row[-1]).name] = int(row[2])
    return counts


def run(n):
    dst = Path("blind") / (n + ".json")
    counts = audit(n)
    if dst.exists():
        old = json.loads(dst.read_text())["stats"]
        if old.get("gated") or (
            old.get("mask", 0) == old["frames"]
            and all(0 <= counts.get((k, f), -1) <= 3000 for _, k, f in ledger[n])
        ):
            return
    try:
        print(n, flush=True)
        count = Counter(dict(gated=1, night=n, frames=len(ledger[n])))
        groups = []
        centers = []
        chains = set()
        for t, k, f in sorted(ledger[n]):
            b = path(k)
            count["l2"] += int((b / "L2" / f).is_file())
            count["l1"] += int((b / "L1" / f.replace("_cat", "")).is_file())
            p = root / "data/heliolincrr" / k / "mask_gaia" / f
            if counts.get((k, f), 0) > 3000:
                count["residual_gate"] += 1
                continue
            if not p.exists():
                from heliolincrr.mask_gaia import mask_gaia_from_l2_file

                count["attempted"] += 1
                p = Path("restored") / k / f
                p.parent.mkdir(exist_ok=True, parents=True)
                if not p.exists():
                    try:
                        info = mask_gaia_from_l2_file(
                            str(b / "L2" / f),
                            str(p),
                            os.environ["GAIA"],
                            gaia_cone_deg=5.0,
                        )
                        if not p.exists():
                            count[info["status"]] += 1
                    except Exception as e:
                        count["error"] += 1
                        print(k, f, repr(e), flush=True)
                if not p.exists():
                    continue
                count["added"] += 1
            with fits.open(io.BytesIO(gzip.decompress(p.read_bytes()))) as h:
                hd = h[1].header
                pos = np.deg2rad(
                    [hd.get("CEN_RA", hd["CRVAL1"]), hd.get("CEN_DEC", hd["CRVAL2"])]
                )
                a = h[1].data
                if len(a) > 3000:
                    count["residual_gate"] += 1
                    continue
                idx = ~np.isin(a["objID"], list(block[k, f]))
                tab = Table(
                    {
                        col: a[col][idx]
                        for col in [
                            "objID",
                            "RA_Win",
                            "DEC_Win",
                            "Mag_PSF",
                            "Flag",
                            "Flag_ISO",
                            "Flag_ISO_Num",
                        ]
                        if col in a.names
                    }
                )
                if not {"Flag_ISO", "Flag_ISO_Num"} <= set(tab.colnames):
                    count["iso_missing"] += 1
            count["mask"] += 1
            tab.rename_columns(
                ["RA_Win", "DEC_Win", "Mag_PSF"], ["RA", "DEC", "MAG_PSF"]
            )
            tab = tab[
                clean_flags(tab) & np.isfinite(tab["RA"]) & np.isfinite(tab["DEC"])
            ]
            count["clean"] += len(tab)
            pick = (
                np.flatnonzero(
                    angular_separation(*pos, *np.array(centers).T) < np.deg2rad(0.5)
                )
                if centers
                else []
            )
            if not len(pick):
                groups.append([])
                centers.append(pos)
            groups[pick[0] if len(pick) else -1].append((t, f, tab))
        count["groups"] = len(groups)
        for g in groups:
            if len(g) < 2:
                continue
            ts, files, tabs = zip(*g)
            count["multi"] += 1
            tabs = tr.remove_static_sources(tabs, 2.0, 2)
            count["after_static"] += sum(map(len, tabs))
            chunks = []
            for i, j in tr.exposure_pairs(files, ts, 10):
                a = tr.pair_two_exposures(
                    tabs[i], tabs[j], 5, 750, 1.0, files[i], files[j], ts[i], ts[j]
                )
                if a is not None:
                    chunks.append(a)
                if sum(map(len, chunks)) > 100000:
                    break
            if not chunks:
                continue
            if sum(map(len, chunks)) > 100000:
                count["over_cap"] += 1
                continue
            a = vstack(chunks)
            a["tracklet_id"] = np.arange(len(a))
            count["pairs"] += len(a)
            rows = lin.prepare_tracklet_rows(a)
            o, i, _ = lin.build_edges(rows, 5, 10, True)
            ways = {}
            for u in sorted(
                range(len(rows)), key=lambda j: rows[j]["start_mjd"], reverse=True
            ):
                ways[u] = sum(ways[v] for v in o.get(u, [])) or 1
            total = sum(ways[u] for u in o if o[u] and not i.get(u))
            if total > 200000:
                count["saturated_groups"] += 1
                count["unmaterialized_paths"] += total
                continue
            paths = lin.enumerate_maximal_paths(rows, o, i)
            count["paths"] += len(paths)
            for ix in paths:
                chains.add(
                    tuple(
                        [Path(rows[x]["start_key"]).name for x in ix]
                        + [Path(rows[ix[-1]]["end_key"]).name]
                    )
                )
        count["unique_paths"] = len(chains)
        dst.write_text(json.dumps(dict(stats=count, members=sorted(chains))))
    except Exception:
        print(n, flush=True)
        traceback.print_exc()


if __name__ == "__main__":
    Path("blind").mkdir(exist_ok=True)
    with ProcessPoolExecutor(int(sys.argv[1])) as pool:
        list(pool.map(run, sys.argv[2:] or list(ledger)))
