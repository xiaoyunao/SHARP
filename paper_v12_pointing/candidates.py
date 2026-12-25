"""Select all, and only, historical pre-screen unidentified rows before profile fitting."""

import os, sys, json, time
from collections import defaultdict
from pathlib import Path
from multiprocessing import get_context
from complete import finish


def build():
    pending = []
    counts = [0, 0, 0, 0]
    for p in sorted(Path("private/graph").glob("*.json")):
        n = p.stem
        graph = json.loads(p.read_bytes())
        geometry = json.loads((Path("private/geometry") / p.name).read_bytes())["votes"]
        jobs = defaultdict(set)
        priority = set()
        for r in graph["links"]:
            if not r["candidate"]:
                continue
            assert r["fit_ok"] and r["known_members"] == 0
            counts[0] += 1
            for f, i in r["seq"]:
                jobs[f].add(i)
                if geometry[r["hash"]]["test"] == "R":
                    priority.add(f)
        counts[1] += len(jobs)
        counts[2] += sum(len(v) for v in jobs.values())
        counts[3] += len(priority)
        present = {f.name for f in (Path("private/votes") / n).glob("*.json")}
        pending.extend(
            [
                (f not in priority, n, f, sorted(ids))
                for f, ids in jobs.items()
                if f + ".json" not in present
            ]
        )
    print("candidate paths, frames, detections, reverse frames", counts)
    assert counts == [9897, 12697, 29509, 4877]
    print("pending", len(pending), "including reverse", sum(not x[0] for x in pending))
    Path("private/candidate_jobs.json").write_text(json.dumps(sorted(pending)))


def frame(job):
    try:
        return finish(job)
    except Exception as e:
        print("failed", job, repr(e), flush=True)
        return -1


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build()
        sys.exit()
    workers, part, parts = map(int, sys.argv[1:4])
    tasks = json.loads(Path("private/candidate_jobs.json").read_bytes())[part::parts]
    print("jobs", len(tasks), "reverse first", sum(not x[0] for x in tasks), flush=True)
    start = time.monotonic()
    errors = done = 0
    with get_context("fork").Pool(workers, maxtasksperchild=120) as pool:
        for i, result in enumerate(
            pool.imap_unordered(frame, [j[1:] for j in tasks]), 1
        ):
            errors += int(result < 0)
            done += max(0, result)
            if i % 20 == 0 or i == len(tasks):
                print(
                    "complete",
                    i,
                    done,
                    errors,
                    round(time.monotonic() - start, 2),
                    flush=True,
                )
    assert not errors
