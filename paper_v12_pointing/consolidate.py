"""Consolidate the shared checkpoint shards on the analysis node, then validate."""

import json, os, sys, subprocess, traceback
from multiprocessing import get_context
from pathlib import Path
from complete import prepare, finish, path


def merge(job):
    dst = path(job)
    source = Path(os.environ["VOTES"]) / job[0] / dst.name
    try:
        if not dst.exists() and source.exists():
            content = source.read_bytes()
            json.loads(content)
            dst.parent.mkdir(parents=True, exist_ok=True)
            tmp = dst.with_suffix(".tmp")
            tmp.write_bytes(content)
            tmp.replace(dst)
        return finish(job)
    except Exception:
        return (job, traceback.format_exc())


if __name__ == "__main__":
    jobs = prepare()
    assert len(jobs) == 41370 and sum(len(x[2]) for x in jobs) == 436772
    failed = 0
    with get_context("fork").Pool(
        int(os.environ["SLURM_CPUS_PER_TASK"]), maxtasksperchild=300
    ) as pool:
        for i, v in enumerate(pool.imap_unordered(merge, jobs), 1):
            if not isinstance(v, int):
                failed += 1
                print(v, flush=True)
            if i % 1000 == 0:
                print(i, failed, flush=True)
    assert not failed, failed
    os.environ.pop("VOTES")
    subprocess.run([sys.executable, "-u", "census.py"], check=True)
    subprocess.run([sys.executable, "verify.py", "release"], check=True)
