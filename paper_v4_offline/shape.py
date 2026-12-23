import csv, json, gzip, os
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from heliolincrr.unknown_morphology import catalog_frame, psf_frame, majority


def evaluate(fn, rows, pool):
    tasks = defaultdict(set)
    for q in rows.values():
        for k, f, i in q:
            tasks[k, f].add(i)
    print(fn.__name__, len(tasks))
    args = [
        (
            Path(os.environ["ARCH"]) / ("2025" if k.startswith("2025") else ""),
            k,
            f.replace("_cat.fits", ".fits"),
            sorted(tasks[k, f]),
        )
        for k, f in tasks
    ]
    d = {}
    for (k, f), result in zip(tasks, pool.map(fn, args)):
        for i, v in result["observations"].items():
            d[k, f, int(i)] = v
    return d


if __name__ == "__main__":
    select = {
        r["member_hash"]
        for r in csv.DictReader(gzip.open("private/paths.csv.gz", "rt"))
        if "likely" in (r["parallel"], r["standard_only"]) or r["night"] == "20260413"
    }
    targets = {
        h: [(k, f, i) for t, x, y, f, i in q]
        for h, k, q in json.loads(Path("private/arcs.json").read_text())
        if h in select
    }
    with ProcessPoolExecutor(2) as pool:
        cat = evaluate(catalog_frame, targets, pool)
        cv = {
            h: majority([cat[key]["catalog_bad"] for key in q])
            for h, q in targets.items()
        }
        psf = evaluate(
            psf_frame, {h: q for h, q in targets.items() if cv[h] == "normal"}, pool
        )
        with open("private/shape.csv", "w") as out:
            w = csv.writer(out)
            w.writerow(["member_hash", "cat_new", "psf_new"])
            for h, q in targets.items():
                pv = (
                    majority([psf[key]["psf_bad"] for key in q])
                    if cv[h] == "normal"
                    else "not_attempted"
                )
                w.writerow([h, cv[h], pv])
