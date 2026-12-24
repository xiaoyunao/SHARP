"""Retain historical edges and the v6 checking functions. Rebuild only known controls."""

import sys, os

sys.path.insert(0, os.environ["P"])
from parent import load
import hashlib
from pathlib import Path

sys.path.insert(0, "private")
import downstream as old
from shape import evaluate
from heliolincrr.pointing_check import check, Night, COLUMNS, field
from heliolincrr.unknown_morphology import catalog_frame, psf_frame, majority
import numpy as np, pandas as pd
from astropy.io import fits
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor


def historical(n):
    d = Path(os.environ["P"]) / "data/heliolincrr" / n
    folder = d / "tracklets_linreproj"
    if not any(
        "vmin=3.0 vmax=63.0" in p.read_text(errors="ignore")[:1500]
        for p in folder.glob("*log")
    ):
        return set()
    t = fits.getdata(folder / f"tracklets_{n}_ALL.fits")
    e = fits.getdata(d / "rr_links/link_edges.fits")
    pairs = {
        str(j): ((Path(f).name, int(i)), (Path(g).name, int(k)))
        for j, f, i, g, k, v, x, u, w in zip(
            *(
                t[c]
                for c in "tracklet_id file1 objID1 file2 objID2 v_arcsec_hr dmag exp_i exp_j".split()
            )
        )
        if 3 <= v <= 63 and abs(x) <= 1 and w == u + 1
    }
    return {
        pairs[l] + (pairs[r][1],)
        for l, r, x, y in zip(
            *(
                e[c]
                for c in "src_tracklet_id dst_tracklet_id speed_diff_arcsec_per_hour direction_diff_deg".split()
            )
        )
        if x <= 5
        and y <= 10
        and l in pairs
        and r in pairs
        and pairs[l][1] == pairs[r][0]
    }


def run(path):
    n = path.stem
    a = dict(np.load(path))
    frames = a["frames"]
    obs = a["obs"]
    for f, i in old.block[n]:
        obs = obs[~np.isin(obs[:, 0], np.flatnonzero(frames == f)) | (obs[:, 1] != i)]
    std = np.array([(n, f) in old.ledger for f in frames], dtype=bool)
    keep = set()
    drop = set()
    for f, i in reject[n]:
        drop.add((str(f), int(i)))
    if drop:
        mask = np.array(
            [(str(frames[int(k)]), int(v)) not in drop for k, v in obs[:, :2]],
            dtype=bool,
        )
        obs = obs[mask]
    model = Night(frames, a["meta"], obs[std[obs[:, 0].astype(int)]])
    edges = historical(n)
    if not edges:
        return [], {}
    records = []
    members = {}

    def add(fs, v, typ, name, det=None):
        keys = tuple((str(f), int(i)) for f, i in zip(fs, v[:, 0]))
        h = old.key(n, fs, v[:, 0])
        linked = all(keys[j : j + 3] in edges for j in range(len(keys) - 2))
        if det is None:
            r = model.evaluate(fs, v)
        else:
            r = det
        records.append(
            dict(night=n, member_hash=h, kind=typ, object=name, linked=linked, **r)
        )
        if linked:
            members[h] = [(n, f, i) for f, i in keys]

    if "ksource_file" in a:
        groups = defaultdict(list)
        files = a["ksource_file"].astype(str)
        for i, (f, num, name) in enumerate(zip(files, a["knumber"], a["kname"])):
            label = str(int(num)) if num > 0 else "S" + str(name).strip()
            key = (str(f), int(a["kobjID"][i]), label)
            if key in approved[n]:
                keep.add(key)
                groups[(label, field(f))].append(i)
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
            sources = set(map(tuple, rows[:, :2]))
            extra_rows = rows[std[rows[:, 0].astype(int)]]
            for j in range(len(ix) - 2):
                q = rows[j : j + 3]
                if not std[q[:, 0].astype(int)].all():
                    continue
                near = np.empty((0, 8))
                if g in model.groups:
                    data, tree = model.groups[g]
                    near = data[tree.query_ball_point(q[1, 2:4], 55)]
                    near = near[[tuple(x[:2]) not in sources for x in near]]
                ext = extra_rows[
                    np.linalg.norm(extra_rows[:, 2:4] - q[1, 2:4], axis=1) <= 55
                ]
                add(
                    files[ix[j : j + 3]],
                    q[:, 1:],
                    "control",
                    name,
                    check(q, model.meta, np.vstack([near, ext])),
                )
    if approved[n] - keep:
        print("outside cache", n, len(approved[n] - keep))
    return records, members


if __name__ == "__main__":
    import multiprocessing as mp

    c = load()
    d = pd.read_parquet("private/audit.parquet")
    approved = defaultdict(set)
    reject = defaultdict(set)
    before = pd.read_csv(
        Path(os.environ["OLD"]) / "private/window.csv.gz", low_memory=False
    )
    before = before[(before.kind == "control") & before.linked]
    for n, g in c.groupby("night"):
        approved[n] = set(zip(g.source_file, g.objID.astype(int), g.key))
    for n, g in d[~d.keep].groupby("night"):
        reject[n] = set(zip(g.source_file, g.objID.astype(int)))
    for n in approved:
        assert not reject[n].intersection({k[:2] for k in approved[n]})
    del c, d
    paths = [
        old.A / "cache" / f"{n}.npz"
        for n in approved
        if (old.A / "cache" / f"{n}.npz").exists()
    ]
    print("cache", len(paths), "nights", len(approved))
    with ProcessPoolExecutor(6, mp_context=mp.get_context("fork")) as pool:
        result = list(pool.map(run, paths))
    members = {k: v for _, m in result for k, v in m.items()}
    d = pd.DataFrame([r for rows, _ in result for r in rows if r["linked"]])
    assert d.member_hash.is_unique

    def valid(d):
        return d[(d.extra >= 5) & (d.span_px >= 5) & (d.extra_span_min >= 5)]

    sample = valid(d).copy()
    print(
        "controls",
        len(d),
        len(sample),
        sample.object.nunique(),
        sample.night.nunique(),
        sample.status.value_counts(),
    )
    print("intersection", len(set(before.member_hash) & set(d.member_hash)))
    assert len(before) == 20549 and len(valid(before)) == 9666
    d.to_csv("private/controls.csv.gz", index=False)
    rows = []
    for label, o, a in [("linked", before, d), ("test", valid(before), sample)]:
        rows.append(
            dict(
                sample=label,
                before=len(o),
                after=len(a),
                added=len(set(a.member_hash) - set(o.member_hash)),
                lost=len(set(o.member_hash) - set(a.member_hash)),
                objects=a.object.nunique(),
                nights=a.night.nunique(),
                reverse=a.status.isin(["possible", "likely"]).sum(),
                positive=(a.status == "likely").sum(),
            )
        )
    pd.DataFrame(rows).to_csv("tables/controls.csv", index=False)
    sample["triplet"] = sample.member_hash.map(
        lambda h: tuple(f for n, f, i in members[h])
    )
    top = (
        sample.groupby(["night", "triplet"])
        .size()
        .sort_values(ascending=False)
        .reset_index()
        .drop_duplicates("night")
        .head(8)
    )
    sample = sample.merge(top[["night", "triplet"]])
    frozen = pd.read_csv("base/profiles.csv")
    q = frozen.query("kind=='archive'")
    assert len(q) == 22 and len(q.query("stage=='pointing'")) == 9
    print(
        q.groupby("stage").size(),
        q.query("stage=='pointing'")[["pointing_arcsec", "linear_arcsec"]].median(),
    )
    oldset = set(frozen.query("kind=='control'").member_hash)
    targets = {h: members[h] for h in sample.member_hash if h not in oldset}
    print(top, len(targets), len(oldset - set(sample.member_hash)))
    votes = frozen.set_index("member_hash")[["width", "psf"]].to_dict("index")
    if targets:
        with ProcessPoolExecutor(3) as pool:
            cat = evaluate(catalog_frame, targets, pool)
            psf = evaluate(psf_frame, targets, pool)
        for h, z in targets.items():
            votes[h] = dict(
                width=majority([cat[x]["catalog_bad"] for x in z]),
                psf=majority([psf[x]["psf_bad"] for x in z]),
            )
    for col in ["width", "psf"]:
        sample[col] = [votes[h][col] for h in sample.member_hash]
    sample["frozen"] = sample.member_hash.isin(oldset)
    sample[
        [
            "night",
            "member_hash",
            "extra",
            "span_px",
            "extra_span_min",
            "status",
            "width",
            "psf",
            "frozen",
        ]
    ].to_csv("tables/profile_controls.csv", index=False)
    print(sample.groupby(["width", "psf"]).size())
