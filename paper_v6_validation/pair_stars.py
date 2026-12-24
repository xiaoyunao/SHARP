"""Make disjoint-per-class star pairs and a two-fold calibration check."""

import os, sys
from pathlib import Path
import pandas as pd, numpy as np
from concurrent.futures import ProcessPoolExecutor

a = pd.read_csv("ledger.csv").rename(columns={"mjd": "mid"})
meta = pd.read_csv("private/meta.csv").set_index("eid")
a["field"] = [int(v.split("_")[2]) for v in a.file_name]
n = a.noon_night.astype(int).values
f = a.field.values


def load(file):
    d = pd.read_parquet(file)
    if len(d) == 0:
        return d
    d = d[d.star.notna() & d.m18.between(10, 23)].copy()
    d["night"] = n[d.eid]
    d["field"] = f[d.eid]
    # source_id low bits are structured, so mix before assigning folds
    d["rand"] = pd.util.hash_pandas_object(d.star, index=False).values % 1000003
    d["fold"] = d.rand % 2
    return d


def calibrate(file):
    d = load(file)
    if len(d) == 0:
        return pd.DataFrame()
    t = d[d.wref.between(13, 17) & (d.error < 0.05)].copy()
    t["dz"] = t.wref - t.m18
    t["dc"] = t.m18 - t.mag
    return t[["eid", "fold", "dz", "dc"]]


def pair(file):
    d = load(file)
    if len(d) < 2:
        return None
    d["opp"] = 1 - d.fold
    d = d.join(cal, on=["eid", "opp"])
    d["check"] = d.mag + d.shift_mag
    d["channel"] = 1 + (d.x // 1152).astype(int) + 8 * (d.y > 4616)
    d["time"] = a.mid.values[d.eid]
    d = d.sort_values(["star", "time"])
    # For each star use at most one pair per class. Earlier epoch first.
    result = []
    for cat, keys in [
        ("same", ["star", "field", "night"]),
        ("night", ["star", "field"]),
        ("field", ["star", "night"]),
        ("both", ["star"]),
    ]:
        g = d[d.duplicated(keys, keep=False)]
        if g.empty:
            continue
        l = g.drop_duplicates(keys)
        r = g.drop_duplicates(keys, keep="last")
        b = l.merge(r, on=keys, suffixes=["", "2"])
        if cat in ("night", "both"):
            b = b[b.night != b.night2]
        if cat in ("field", "both"):
            b = b[b.field != b.field2]
        if b.empty:
            continue
        # One baseline per star, longest qualifying endpoint pair
        b["dt"] = b.time2 - b.time
        b = b.sort_values("dt", ascending=False).drop_duplicates("star")
        s = pd.DataFrame(
            dict(cls=cat, hash=b.rand, star=b.star, W=b.wref, color=b.color, amp=b.amp)
        )
        for key in ["eid", "mag", "error", "check", "channel", "x", "y"]:
            s[key + "1"] = b[key]
            s[key + "2"] = b[key + "2"]
        s = s[s.error1.between(0.0001, 0.35) & s.error2.between(0.0001, 0.35)]
        if len(s):
            result.append(s)
    if result:
        pd.concat(result).to_parquet("pairs/" + file.name, index=False)


if __name__ == "__main__":
    files = sorted(Path("matched").glob("*parquet"))
    Path("pairs").mkdir(exist_ok=True)
    with ProcessPoolExecutor(int(os.getenv("SLURM_CPUS_PER_TASK",3))) as pool:
        q = pd.concat(pool.map(calibrate, files), ignore_index=True)
    c = q.groupby(["eid", "fold"]).agg(
        N=("dz", "size"), dz=("dz", "median"), dc=("dc", "median")
    )
    c["shift_mag"] = (c.dz + c.dc).where(c.N >= 20)
    c.to_csv("private/cal.csv")
    cal = c[["shift_mag"]]
    with ProcessPoolExecutor(int(os.getenv("SLURM_CPUS_PER_TASK",3))) as pool:
        list(pool.map(pair, files))
    print("cal", len(c), c.shift_mag.count(), len(files))
