"""Create exposure jobs only from admitted paths and resume any incomplete frames."""

from pathlib import Path
from collections import defaultdict
from multiprocessing import get_context
import json, os, sys
from profiles import both, path


def targets(links):
    d = defaultdict(set)
    for x in links:
        if not x["candidate"]:
            continue
        for f, i in x["seq"]:
            d[f].add(i)
    return d


def admitted(group, geo):
    return [
        x
        for x in group["links"]
        if x["candidate"] and geo["votes"][x["hash"]]["test"] == "R"
    ]


def prepare():
    alljobs = []
    for file in sorted(Path("private/graph").glob("*.json")):
        g = json.loads(file.read_text())
        geo = json.loads((Path("private/geometry") / file.name).read_bytes())
        for f, ids in sorted(targets(admitted(g, geo)).items()):
            alljobs.append((file.stem, f, sorted(ids)))
    return alljobs


def finish(j):
    n, f, ids = j
    if path(j).exists():
        seen = json.loads(path(j).read_bytes())
        if set(ids) <= set(seen["ids"]) and all(str(i) in seen["votes"] for i in ids):
            return 0
    return both(j)


if __name__ == "__main__":
    jobs = prepare()
    print(len(jobs), sum(len(j[2]) for j in jobs))
    assert sum(len(j[2]) for j in jobs) == 8703
    if "replay" in sys.argv:
        jobs = [j for j in jobs if j[0] == "20260414"]
    print(len(jobs), "to verify")
    with get_context("fork").Pool(
        int(os.getenv("SLURM_CPUS_PER_TASK", "2")), maxtasksperchild=250
    ) as pool:
        completed = sum(pool.imap_unordered(finish, jobs))
    print("new measurements", completed)
