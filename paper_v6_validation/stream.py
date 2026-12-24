"""Match completed catalogs in disjoint batches while archive reads continue."""
from pathlib import Path
import os, time, sys
import pandas as pd
import gaia
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

base = Path.cwd()
workers = int(os.environ.get("SLURM_CPUS_PER_TASK", 3))


def combine(group):
    name, paths = group
    q = pd.concat([pd.read_parquet(p) for p in paths], ignore_index=True)
    assert not q.duplicated(["eid", "star"]).any()
    q.sort_values("eid", kind="stable").to_parquet(base/"matched"/name, index=False)


def match(folder, files):
    folder.mkdir()
    os.chdir(folder)
    Path("tiles").symlink_to(base/"tiles")
    for sub in ("parts", "matched"):
        Path(sub).mkdir()
    groups = defaultdict(list)
    meta = []
    blocks = [(i, files[i:i+100]) for i in range(0, len(files), 100)]
    with ProcessPoolExecutor(workers) as pool:
        for m, tiles in pool.map(gaia.readblock, blocks):
            meta.extend(m)
            for tile, p in tiles.items():
                groups[tile].append(p)
        list(pool.map(gaia.gettile, sorted(groups)))
        list(pool.map(gaia.reduce, groups.items()))
    pd.DataFrame(meta, columns="eid detected thinned zp c8 gain fwhm sky raw_identity".split()).to_csv("done.csv", index=False)
    os.chdir(base)


if __name__ == "__main__":
    target = len(gaia.a)
    while True:
        done = sorted(base.glob("chunk*/done.csv"))
        meta = pd.concat([pd.read_csv(p) for p in done]) if done else pd.DataFrame(columns=["eid"])
        seen = set(meta.eid)
        assert len(seen) == len(meta)
        if len(seen) == target:
            break
        paths = sorted(f for f in (base/"stars").glob("*.npz") if int(f.stem) not in seen and f.stat().st_mtime < time.time()-3)
        if len(paths) < min(4000, target - len(seen)):
            time.sleep(25)
            continue
        print("Completed", len(seen), "matching", len(paths), flush=True)
        match(base/f"chunk{len(done):03d}", paths)
    assert seen == set(range(target))
    meta.sort_values("eid").to_csv("private/meta.csv",index=False)
    groups = defaultdict(list)
    (base/"matched").mkdir()
    for p in base.glob("chunk*/matched/*.parquet"):
        groups[p.name].append(p)
    with ProcessPoolExecutor(workers) as pool:
        list(pool.map(combine,groups.items()))
    print("Merged", target, len(groups), flush=True)
