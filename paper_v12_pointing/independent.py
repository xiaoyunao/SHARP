"""Independently recompute candidate ABC from the private exposure checkpoints."""

from pathlib import Path
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from math import ceil
import csv, json, os


def vote(v):
    k = ceil(2 * len(v) / 3)
    n = v.count(True)
    if n >= k:
        return "reject"
    if n + v.count(None) < k:
        return "pass"
    return "unknown"


def link(a):
    c, p = [vote([x[k] for x in a]) for k in ["catalog_bad", "psf_bad"]]
    if "reject" in (c, p):
        return "B_reverse_profile_reject"
    if c == p == "pass":
        return "C_reverse_profile_pass"
    return "U_reverse_unresolved"


def read(file):
    g = json.loads(file.read_bytes())
    geom = json.loads((Path("private/geometry") / file.name).read_bytes())["votes"]
    d = Path(os.getenv("VOTES", "private/votes")) / file.stem
    files = {}
    cells = Counter()
    for item in g["links"]:
        if not item["fit_ok"] or item["known_members"] != 0:
            continue
        r = geom[item["hash"]]
        if r["status"] not in ("possible", "likely"):
            continue
        v = []
        for f, i in item["seq"]:
            if f not in files:
                files[f] = json.loads((d / (f + ".json")).read_bytes())["votes"]
            v.append(files[f][str(i)])
        cells["A_reverse"] += 1
        cells[link(v)] += 1
        if r["status"] == "likely":
            cells["automatic"] += 1
    return g["stats"]["night"], cells


def main():
    with ThreadPoolExecutor(10) as pool:
        records = dict(pool.map(read, Path("private/graph").glob("*.json")))
    sums = sum(records.values(), Counter())
    assert len(records) == 168 and sums["A_reverse"] == 2897 and sums["automatic"] == 44
    print(sums)
    with open("release/nightly.csv") as f:
        for row in csv.DictReader(f):
            independent = records.pop(row["night"])
            for k in [
                "A_reverse",
                "B_reverse_profile_reject",
                "C_reverse_profile_pass",
                "U_reverse_unresolved",
                "automatic",
            ]:
                assert int(row[k]) == independent[k], (row["night"], k)
    assert not records
    print("Independent vote count agrees on all 168 nights.")


if __name__ == "__main__":
    main()
