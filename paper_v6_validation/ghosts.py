import sys, os, hashlib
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

want = set(pd.read_csv("private/allow.csv").member_hash)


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
    model = Night(frames, a["meta"], obs[std[obs[:, 0].astype(int)]])
    edges = historical(n)
    records = []
    members = {}

    def add(fs, v, typ, name, det=None):
        keys = tuple((str(f), int(i)) for f, i in zip(fs, v[:, 0]))
        h = old.key(n, fs, v[:, 0])
        if typ == "archive" and h not in want:
            return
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

    if "utrk_sub" in a:
        for lab in np.unique(a["utrk_sub"]):
            if (n, lab) in old.skip:
                continue
            ix = np.flatnonzero(a["utrk_sub"] == lab)
            ix = ix[np.argsort(a["umjd"][ix])]
            fs = a["ucatalog_name"][ix].astype(str)
            if all((n, f) in old.ledger for f in fs):
                v = np.column_stack(
                    [a["u" + c][ix] for c in COLUMNS[:-1]] + [np.zeros(len(ix))]
                )
                add(fs, v, "archive", "")
    if "ksource_file" in a:
        groups = defaultdict(list)
        files = a["ksource_file"].astype(str)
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
    return records, members


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        result = list(
            pool.map(
                run,
                sorted(
                    p
                    for p in (old.A / "cache").glob("*.npz")
                    if "20251115" <= p.stem <= "20261115"
                ),
            )
        )
    d = pd.DataFrame([r for rows, _ in result for r in rows])
    members = {k: v for _, m in result for k, v in m.items()}
    d.to_csv("private/window.csv.gz", index=False)
    print(d.groupby(["kind", "linked", "status"]).size())
    sample = d[
        d.linked & (d.kind == "control") & (d.extra >= 5) & (d.span_px >= 5)
    ].copy()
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
    targets = {
        h: members[h]
        for h in list(sample.member_hash)
        + list(d.query("kind=='archive' and linked and status=='likely'").member_hash)
    }
    with ProcessPoolExecutor(3) as pool:
        cat = evaluate(catalog_frame, targets, pool)
        psf = evaluate(psf_frame, targets, pool)
    rows = []
    for h, q in targets.items():
        rows.append(
            dict(
                member_hash=h,
                width=majority([cat[x]["catalog_bad"] for x in q]),
                psf=majority([psf[x]["psf_bad"] for x in q]),
            )
        )
    pd.DataFrame(rows).to_csv("private/profile.csv", index=False)
