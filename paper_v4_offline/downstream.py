"""Evaluate frozen review inputs and overlapping known windows using deployed functions."""

import csv, os, hashlib
from pathlib import Path
from collections import defaultdict
import numpy as np
from heliolincrr.pointing_check import Night, COLUMNS, field, check
from concurrent.futures import ProcessPoolExecutor

A = Path(os.environ["A"])
skip = {(r["night"], r["trk_sub"]) for r in csv.DictReader(open("private/skip.csv"))}
block = defaultdict(list)
for n, f, i in csv.reader(open("private/block.csv")):
    block[n].append((f, int(i)))
ledger = {
    (r["night"], r["file_name"].split(".fits")[0] + "_cat.fits.gz")
    for r in csv.DictReader(open("private/ledger.csv"))
}


def key(n, fs, ids):
    return hashlib.sha256(
        (
            n
            + "|"
            + "|".join(sorted(str(f) + ":" + str(int(i)) for f, i in zip(fs, ids)))
        ).encode()
    ).hexdigest()


def run(path):
    n = path.stem
    a = dict(np.load(path))
    obs = a["obs"]
    for f, i in block[n]:
        obs = obs[
            ~np.isin(obs[:, 0], np.flatnonzero(a["frames"] == f)) | (obs[:, 1] != i)
        ]
    model = Night(a["frames"], a["meta"], obs)
    reviews = []
    windows = []
    prev = A / "results_v2" / (n + ".csv")
    old = (
        {
            r["id"]: r
            for r in csv.DictReader(open(prev))
            if r["kind"] == "u" and (n, r["id"]) not in skip
        }
        if prev.exists()
        else {}
    )
    if "utrk_sub" in a:
        for label in sorted(set(a["utrk_sub"])):
            if (n, label) in skip:
                continue
            ix = np.flatnonzero(a["utrk_sub"] == label)
            files = a["ucatalog_name"][ix].astype(str)
            v = np.column_stack(
                [a["u" + c][ix] for c in COLUMNS[:-1]] + [np.zeros(len(ix))]
            )
            if any((f, int(i)) in block[n] for f, i in zip(files, v[:, 0])):
                continue
            r = model.evaluate(files, v)
            reviews.append(
                dict(
                    night=n,
                    member_hash=key(n, files, v[:, 0]),
                    archive_id=label,
                    vote=old.get(label, {}).get("vote", ""),
                    old_status=old.get(label, {}).get("status", ""),
                    standard=all((n, f) in ledger for f in files),
                    size=len(ix),
                    **r
                )
            )
    if "ksource_file" in a and len(a["ksource_file"]) >= 8:
        files = a["ksource_file"].astype(str)
        groups = defaultdict(list)
        for i, (f, num, name) in enumerate(zip(files, a["knumber"], a["kname"])):
            groups[(str(int(num)) if num > 0 else str(name).strip(), field(f))].append(
                i
            )
        vals = np.column_stack(
            [a["k" + c] for c in COLUMNS[:-1]] + [np.zeros(len(files))]
        )
        for (name, g), ix in groups.items():
            if (
                len(ix) < 8
                or not name
                or len(set(files[ix])) != len(ix)
                or any(f not in model.index for f in files[ix])
            ):
                continue
            ix = sorted(ix, key=lambda i: a["kepoch"][i])
            rows = np.column_stack([[model.index[f] for f in files[ix]], vals[ix]])
            if not np.isfinite(rows).all():
                continue
            for j in range(len(ix) - 2):
                q = rows[j : j + 3]
                near = np.empty((0, 8))
                if g in model.groups:
                    data, tree = model.groups[g]
                    near = data[tree.query_ball_point(q[1, 2:4], 55)]
                    sources = set(map(tuple, rows[:, :2]))
                    near = near[[tuple(x[:2]) not in sources for x in near]]
                extra = rows[np.linalg.norm(rows[:, 2:4] - q[1, 2:4], axis=1) <= 55]
                r = check(q, model.meta, np.vstack([near, extra]))
                windows.append(
                    dict(
                        night=n,
                        object=name,
                        group=g,
                        start=j,
                        standard=all((n, f) in ledger for f in files[ix[j : j + 3]]),
                        **r
                    )
                )
    return reviews, windows


if __name__ == "__main__":
    import pandas as pd

    paths = sorted(
        p for p in (A / "cache").glob("*.npz") if "20251115" <= p.stem <= "20261115"
    )
    with ProcessPoolExecutor(3) as pool:
        a, b = zip(*pool.map(run, paths))
    for name, rows in [("reviews", a), ("controls", b)]:
        d = pd.DataFrame([r for night in rows for r in night])
        print(name, len(d), d.status.value_counts())
        d.to_csv("private/" + name + ".csv.gz", index=False)
