"""Measure only the original members of unidentified candidates with reverse motion."""

import sys, json, time
from pathlib import Path
from multiprocessing import get_context
from complete import finish, prepare, path


def build():
    jobs = prepare()
    assert len(jobs) == 4877 and sum(len(j[2]) for j in jobs) == 8703
    pending = [j for j in jobs if not path(j).is_file()]
    print("pending reverse-member frames", len(pending))
    Path("private/reverse_jobs.json").write_text(json.dumps(pending))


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
    tasks = json.loads(Path("private/reverse_jobs.json").read_bytes())[part::parts]
    print("jobs", len(tasks), flush=True)
    start = time.monotonic()
    errors = done = 0
    with get_context("fork").Pool(workers, maxtasksperchild=120) as pool:
        for i, result in enumerate(pool.imap_unordered(frame, tasks), 1):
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
