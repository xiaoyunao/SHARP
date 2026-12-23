import numpy as np, os, json, csv, sys, time
from pathlib import Path
from astropy.table import Table
from astropy.utils import iers
from concurrent.futures import ProcessPoolExecutor
from heliolincrr import orbit_confirm_links as oc

iers.conf.auto_download = False
iers.earth_orientation_table.set(
    iers.IERS_A.open(
        str(Path(os.environ["P"]) / "targeted_observing/cache/iers_current.all")
    )
)


def chunk(batch):
    data = []
    tasks = []
    for j, (h, k, q) in enumerate(batch):
        ids = []
        for a, b in zip(q, q[1:]):
            ids.append(str(len(data)))
            data.append([ids[-1], *a, *b])
        tasks.append((j, np.array(ids)))
    tab = Table(
        rows=data,
        names="tracklet_id mjd1 ra1 dec1 file1 objID1 mjd2 ra2 dec2 file2 objID2".split(),
    )
    oc._init_worker(
        oc.build_tracklet_index(tab),
        oc._pack_tracklets_arrays(tab),
        oc.earth_location_mpc327(),
        oc.build_hypos_default("single-night"),
        0.02,
        35.0,
        140.0,
        5.0,
        5.0,
        3.0,
        8.0,
        5.0,
        0.8,
        1.1,
        1.0,
    )
    results = []
    for task in tasks:
        try:
            v, _ = oc._process_one_link_small(task)
            results.append([batch[task[0]][0], v[4], v[11], v[8], v[10]])
        except Exception as e:
            print(repr(e))
            results.append([batch[task[0]][0], None, None, None, None])
    return results


if __name__ == "__main__":
    rows = json.loads(Path("private/arcs.json").read_text())
    out = Path("private/fits.csv")
    done = (
        {r["member_hash"] for r in csv.DictReader(out.open())}
        if out.exists()
        else set()
    )
    rows = [r for r in rows if r[0] not in done]
    print(len(rows))
    start = time.time()
    with ProcessPoolExecutor(4) as pool, out.open("a") as f:
        w = csv.writer(f)
        if not done:
            w.writerow(["member_hash", "fit_ok", "is_good", "rms", "max"])
        for i, results in enumerate(
            pool.map(chunk, [rows[i : i + 32] for i in range(0, len(rows), 32)])
        ):
            w.writerows(results)
            f.flush()
            if i % 10 == 0:
                print(i * 32, time.time() - start)
