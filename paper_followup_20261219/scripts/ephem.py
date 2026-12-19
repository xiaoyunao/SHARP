"""Read-only public services. Only 327 IDs for WAMO, published designations + epochs for Horizons."""

import re, requests, time, json, hashlib
from datetime import datetime, timezone
import pandas as pd
import numpy as np
from annual import A, P, T, ledger, match


def now():
    return datetime.now(timezone.utc).isoformat()


def data():
    r = pd.read_csv(A / "tables/retained_linkages.csv")
    q = r.merge(
        pd.read_csv(P / "cross.csv"),
        on=["night", "trk_sub", "linkage_id"],
        validate="1:1",
        suffixes=("", "_x"),
    )
    assert (
        len(q) == len(r)
        and (q.image_names == q.image_names_x).all()
        and (q.n_obs == q.observations).all()
    )
    m = pd.read_csv(P / "morph.csv")
    assert m.rows.eq(1).all()
    m["mid"] = m.header_mjd + m.exp / 172800
    m = m.merge(q, on=["night", "trk_sub"], validate="m:1")
    for row in m.itertuples():
        assert row.image == row.image_names.split(";")[row.seq] and row.oid == int(
            row.objids.split(";")[row.seq]
        )
    return m


def wamo(m):
    path = P / "wamo.json"
    if path.exists():
        return
    ids = sorted(set(m.trk_sub + " 327"))
    out = {"date": now(), "found": [], "not_found": [], "malformed": []}
    for k in range(0, len(ids), 60):
        res = requests.get(
            "https://data.minorplanetcenter.net/api/wamo",
            json=ids[k : k + 60],
            timeout=45,
        )
        res.raise_for_status()
        for key in ["found", "not_found", "malformed"]:
            out[key].extend(res.json().get(key, []))
    print("wamo", len(out["found"]))
    path.write_text(json.dumps(out))


def query(obj, mjd, site="327@399"):
    args = dict(
        format="json",
        COMMAND="'" + obj + "'",
        CENTER="'" + site + "'",
        TLIST=" ".join("'%.10f'" % (x + 2400000.5) for x in mjd),
        QUANTITIES="'1,3,9,36'",
        CSV_FORMAT="YES",
        ANG_FORMAT="DEG",
        EXTRA_PREC="YES",
        TIME_DIGITS="FRACSEC",
        OBJ_DATA="NO",
    )
    if site == "coord@399":
        args.update(COORD_TYPE="'GEODETIC'", SITE_COORD="'100.0313,26.6974,3.227'")
    path = P / (hashlib.sha256(json.dumps(args).encode()).hexdigest() + ".json")
    if not path.exists():
        time.sleep(0.35)
        r = requests.get(
            "https://ssd.jpl.nasa.gov/api/horizons.api", params=args, timeout=35
        )
        r.raise_for_status()
        path.write_text(json.dumps(dict(t=now(), args=args, result=r.json()["result"])))
    response = json.loads(path.read_text())
    text = response["result"]
    if "$$SOE" not in text:
        ids = re.findall(r"^\s*(9\d{7})\s+(\d{4})\s+", text, re.M)
        if ids and obj.endswith(";"):
            return query(max(ids, key=lambda r: r[1])[0] + ";", mjd, site)
        raise ValueError(text[-120:])
    rows = [
        r.split(",")
        for r in text.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    ]
    assert len(rows) == len(mjd)
    v = pd.DataFrame(
        [row[3:11] for row in rows],
        columns=[
            "a",
            "d",
            "east_rate",
            "north_rate",
            "v",
            "sb",
            "sigma3_ra",
            "sigma3_dec",
        ],
    ).apply(pd.to_numeric, errors="coerce")
    v["query_utc"] = response["t"]
    return v


def offsets(x, y):
    dx = (
        ((x.ra.values - y.a.values + 180) % 360 - 180)
        * np.cos(np.deg2rad(y.d.values))
        * 3600
    )
    dy = (x.dec.values - y.d.values) * 3600
    return dx, dy, np.hypot(dx, dy)


def targets(m):
    results = []
    for name, x in m.groupby("iau_designation"):
        obj = (
            str({"Jupiter": 500, "Saturn": 600}[name.split()[0]] + int(name.split()[1]))
            if name.startswith(("Jupiter", "Saturn"))
            else name + ";"
        )
        x = x.sort_values("mid").reset_index(drop=True)
        try:
            y = query(obj, x.mid)
            y["dx"], y["dy"], y["oc"] = offsets(x, y)
            y["trk_sub"] = x.trk_sub
            y["seq"] = x.seq
            results.append(y)
            print(name, len(y), round(y.oc.median(), 3))
        except Exception as exc:
            print(name, "unverified", exc)
    pd.concat(results).to_csv(P / "horizons.csv", index=False)


def controls():
    q = match(ledger(), "known_matched").dropna(subset=["noon_night"])
    o = pd.read_csv(A / "figure_data/fig07_objects_orbits_revisits.csv.gz")
    u = pd.read_parquet(P / "objects.parquet")
    rows = []
    for typ, keys in [
        ("NEO", o[o.orbit_class.str.startswith("NEO", na=False)].object_key),
        ("MBA", o[o.orbit_class == "Main belt"].object_key),
        ("slow", u[u.mu.lt(5)].object_key),
        ("Jan03", q[q.noon_night.eq("20260103")].object_key),
    ]:
        x = q[
            q.object_key.isin(keys) & q.asteroid_number.astype(str).str.isnumeric()
        ].copy()
        if typ == "slow":
            x = x.merge(u[u.mu < 5][["object_key", "noon_night"]])
        if typ == "Jan03":
            x = x[x.noon_night.eq("20260103")]
        for obj in sorted(x.asteroid_number.unique(), key=int)[:3]:
            b = x[x.asteroid_number == obj].sort_values("epoch_mjd").head(8).copy()
            b["ra"] = b.pred_ra_deg
            b["dec"] = b.pred_dec_deg
            try:
                for mode, jd, site in [
                    ("Xinglong_mid", b.epoch_mjd, "327@399"),
                    ("Xinglong_start", b.epoch_mjd - 15 / 86400, "327@399"),
                    ("GMG_mid", b.epoch_mjd, "coord@399"),
                ]:
                    y = query(str(obj) + ";", jd, site)
                    y["dx"], y["dy"], y["oc"] = offsets(b, y)
                    y["group"] = typ
                    y["number"] = obj
                    y["mode"] = mode
                    y["exposure"] = b.source_file.values
                    y["night"] = b.night.values
                    rows.append(y)
            except Exception as e:
                print(obj, e)
    pd.concat(rows).drop(columns=["a", "d", "sb"]).to_csv(
        T / "ephemeris_controls.csv", index=False
    )


if __name__ == "__main__":
    m = data()
    try:
        wamo(m)
    except Exception as e:
        print("WAMO unavailable", e)
    targets(m)
    controls()
