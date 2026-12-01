"""Batch and cache latest JPL Horizons MPC-327 ephemerides, once per target and time."""
from __future__ import annotations

import argparse
from collections import defaultdict
from contextlib import closing
import csv
import json
import math
from pathlib import Path
import re
import sqlite3
import sys
import time

import requests


URL = "https://ssd.jpl.nasa.gov/api/horizons_file.api"
USER_AGENT = "SHARP-fastmove/1.0 (project contact: https://github.com/xiaoyunao)"
NUMERIC_FIELDS = ("ra_deg", "dec_deg", "vmag", "surface_brightness", "helio_au", "helio_rate_km_s",
                  "range_au", "range_rate_km_s", "phase_deg", "smaa_3sig_arcsec", "smia_3sig_arcsec",
                  "ellipse_theta_deg", "ellipse_area_arcsec2", "pos_rss_3sig_arcsec",
                  "inertial_east_arcsec_hr", "inertial_north_arcsec_hr")
MAX_TIMES = 1200


def read_json(path):
    return json.loads(path.read_text())


def dump(path, value):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, separators=(",", ":"), allow_nan=False))
    tmp.replace(path)


def key_time(time_jd):
    return f"{time_jd:.9f}"


def refine_worthwhile(frame, entry):
    _, ra, dec, rate, mag, dist, _ = entry
    if ra is None or dec is None:
        return True
    min_rate = 2 * frame["seeing_arcsec"] / frame["exptime"]
    if rate < .91*min_rate and dist > .015:
        return False
    r, d = math.radians(ra), math.radians(dec)
    xyz = (math.cos(d)*math.cos(r), math.cos(d)*math.sin(r), math.sin(d))
    cos_angular = sum(a*b for a,b in zip(xyz, frame["center"]))
    margin = .38 if dist > .12 else 1.8 if dist > .025 else 4.8 if dist > .008 else 17.0
    if cos_angular < math.cos(math.radians(frame["half_diag_deg"] + margin)):
        return False
    if dist < .006:
        return True
    zp, sky = frame["ccdzp"], frame["skyrms"]
    if not (zp and zp > 15 and sky and sky > 0):
        return True
    sigma = frame["fwhm_pix"] / 2.35482
    m5 = zp - 2.5 * math.log10(5*sky*math.sqrt(4*math.pi)*sigma)
    q = rate * frame["exptime"] / frame["scale_header"] / (2*sigma)
    ratio = (math.sqrt(math.pi)*q*math.erf(q) + math.expm1(-q*q)) / (q*q) if q > 1e-4 else 1
    apparent_limit = m5 + 1.25 * math.log10(ratio)
    return mag <= apparent_limit + 1.9


def build_manifest(inventory, screen, output, limit=None, old=None, include=None, overrides=(),
                   near_events=None):
    by_object = defaultdict(set)
    requests_by_night = {}
    samples = 0
    additional = defaultdict(lambda: defaultdict(dict))
    if old is not None:
        with old.open() as inp:
            for row in csv.DictReader(inp):
                if include and row["night"] not in include:
                    continue
                object_id = (str(int(float(row["number"]))) if row["number"] else row["name"])
                exposure = Path(row["image_path"]).name.split(".fits")[0]
                additional[row["night"]][exposure][object_id] = [object_id, None, None,
                    float(row["trail_length_arcsec"])/float(row["exptime_sec"]),
                    float(row["mag_v"]), None, "historical_SMT"]
    for text in overrides:
        night, exposure, obj = text.split(":", 2)
        additional[night][exposure][obj] = [obj, None, None, 0.0, None, None, "test_control"]
    for screened in sorted(screen.glob("????????.json")):
        night = screened.stem
        if include and night not in include:
            continue
        preds = read_json(screened)
        meta = read_json(inventory / screened.name)
        by_exposure = {}
        for frame in meta["frames"]:
            key = frame["key"]
            rows = {r[0]:r for r in preds.get(key, []) if refine_worthwhile(frame, r)}
            if near_events is not None:
                for r in near_events.get(night, {}).get(key, []):
                    rows[r[0]] = r
            for obj, value in additional[night][key].items():
                rows.setdefault(obj, value)
            if not rows:
                continue
            start, middle, end = (frame[k] for k in ("jd_start", "jd_mid", "jd_end"))
            for obj, row in sorted(rows.items()):
                fast = (row[3] or 0) > 7.5 or (row[5] is not None and row[5] < .004)
                jds = ([start, (start+middle)/2, middle, (middle+end)/2, end]
                       if fast else [start, middle, end])
                times = [key_time(jd) for jd in jds]
                by_object[obj].update(times)
                by_exposure.setdefault(key, {})[obj] = [times, row[1:]]
                samples += 1
                if limit and samples >= limit:
                    break
            if limit and samples >= limit:
                break
        requests_by_night[night] = by_exposure
        if limit and samples >= limit:
            break
    year = dict(objects={obj: sorted(times) for obj,times in by_object.items()},
                nights=requests_by_night, samples=samples)
    dump(output, year)
    print("manifest", "nights", len(requests_by_night), "predictions", samples, "targets", len(by_object),
          "epochs", sum(map(len, by_object.values())), flush=True)


def scalar(value):
    try:
        answer = float(value)
        return answer if math.isfinite(answer) else None
    except (ValueError, TypeError):
        return None


def parse_num(source, keyword):
    match = re.search(r"\b" + keyword + r"\s*=\s*([+\-.\dEe]+)", source)
    return scalar(match.group(1)) if match else None


def parse_solution(raw):
    beginning = raw.split("Ephemeris /")[0]
    meta = {}
    match = re.search(r"Rec #:\s*(\d+)(.*?)Soln.date:\s*(\S+)\s*# obs:\s*(\d+)\s*\(([^)]+)\)", beginning)
    if match:
        meta.update(record_id=match[1], orbit_has_covariance=("COV" in match[2]),
                    solution_date=match[3], n_obs=int(match[4]), orbit_arc=match[5])
    match = re.search(r"Target body name:\s*(.*?)\s*\{source:\s*([^}]+)\}", raw)
    if match:
        meta.update(horizons_name=match[1], solution=match[2])
    meta.update({label: parse_num(beginning, keyword) for keyword,label in
                 (("EPOCH","epoch_tdb"), ("EC","ecc"), ("QR","q_au"), ("TP","peri_jd_tdb"),
                  ("OM","node_deg"), ("W","argperi_deg"), ("IN","inc_deg"), ("A","a_au"),
                  ("MA","mean_anomaly_deg"), ("H","absolute_h"), ("G","slope_g"), ("MOID","moid_au"),
                  ("OCC","condition_code"), ("Residual RMS","astrometric_rms_arcsec"))})
    return meta


class UnavailableTarget(Exception):
    pass


def parse_response(payload, times):
    signature = payload.get("signature", {})
    if "NASA/JPL" not in signature.get("source", "") or signature.get("version") not in ("1.0", "1.2", "1.3"):
        raise ValueError(f"unrecognized Horizons API signature {signature}")
    raw = payload.get("result") or payload.get("error") or ""
    if "$$SOE" not in raw or "$$EOE" not in raw:
        if re.search("No matches found|No ephemeris for target|Matching small-bodies|Multiple major-bodies",
                     raw, re.IGNORECASE):
            raise UnavailableTarget(raw[-500:].strip())
        raise ValueError(raw[-500:].strip() or "no ephemeris in response")
    if "Peking Observatory, Xinglong Station" not in raw or not re.search(r"R\.A\._+\(ICRF\)", raw):
        raise ValueError("wrong Horizons observatory or astrometric coordinate frame")
    body = raw.split("$$SOE", 1)[1].split("$$EOE", 1)[0].strip()
    result = []
    for row in csv.reader(body.splitlines(), skipinitialspace=True):
        row = [v.strip() for v in row]
        if len(row) != 3 + len(NUMERIC_FIELDS) + 1:
            raise ValueError(f"Horizons column count changed: {row!r}")
        result.append([row[0], dict(zip(NUMERIC_FIELDS, (scalar(v) for v in row[3:-1]), strict=True))])
    if len(result) != len(times) or any(abs(float(epoch)-float(wanted)) > 1.5e-9
                                        for (epoch, _), wanted in zip(result, times)):
        raise ValueError("Horizons returned unexpected epochs")
    if any(data["ra_deg"] is None or data["dec_deg"] is None for _, data in result):
        raise ValueError("Horizons rejected a coordinate")
    meta = parse_solution(raw)
    meta["api_version"] = signature["version"]
    return [(epoch, data) for epoch, (_,data) in zip(times, result, strict=True)], meta


def fetch(session, obj, times, endpoint=URL):
    command = obj + ";" if obj.isdecimal() else f"DES={obj};"
    params = dict(format="json", COMMAND=f"'{command}'", CENTER="'327'",
                  MAKE_EPHEM="'YES'", OBJ_DATA="'YES'", EPHEM_TYPE="'OBSERVER'",
                  REF_SYSTEM="'ICRF'", TLIST=f"'{' '.join(times)}'", TLIST_TYPE="'JD'",
                  TIME_TYPE="'UT'", QUANTITIES="'1,9,19,20,24,37,38,46'",
                  ANG_FORMAT="'DEG'", CAL_FORMAT="'JD'", CSV_FORMAT="'YES'", EXTRA_PREC="'YES'",
                  APPARENT="'AIRLESS'")
    for attempt in range(3):
        try:
            if endpoint.endswith("horizons_file.api"):
                standard = [f"{k}={v}" for k,v in params.items() if k not in {"format","TLIST"}]
                contents = "\n".join(["!$$SOF", *standard, "TLIST=", *(f"'{epoch}'" for epoch in times), ""])
                response = session.post(endpoint, data={"format":"json"},
                                        files={"input":("epochs.txt", contents)}, timeout=(9, 90))
            else:
                response = session.get(endpoint, params=params, timeout=(9, 90))
            response.raise_for_status()
            return parse_response(response.json(), times)
        except UnavailableTarget:
            raise
        except (requests.RequestException, ValueError) as exc:
            if attempt == 2:
                if isinstance(exc, requests.HTTPError):
                    raise RuntimeError(f"Horizons HTTP {exc.response.status_code} for {obj}") from None
                raise
            after = None
            if getattr(exc, "response", None) is not None:
                after = scalar(exc.response.headers.get("Retry-After"))
            time.sleep(max(after or 0, 5 * 3**attempt))


def connect(path):
    conn = sqlite3.connect(path, timeout=120)
    conn.execute("CREATE TABLE IF NOT EXISTS ephem (target TEXT, epoch TEXT, data TEXT, meta TEXT, PRIMARY KEY(target, epoch))")
    conn.execute("CREATE TABLE IF NOT EXISTS unavailable (target TEXT PRIMARY KEY, error TEXT)")
    conn.commit()
    return conn


def ordered_targets(year):
    # Finish objects covering the most frames first and minimize API round trips.
    return sorted(year["objects"], key=lambda o: (-len(year["objects"][o]), o))


def fetch_manifest(manifest, db, output, endpoint=URL, delay=.3, limit=None):
    year = read_json(manifest)
    output.mkdir(parents=True, exist_ok=True)
    requests_made = 0
    done = 0
    with closing(connect(db)) as conn, requests.Session() as session:
        session.headers["User-Agent"] = USER_AGENT
        targets = ordered_targets(year)
        for index, obj in enumerate(targets, 1):
            if conn.execute("SELECT 1 FROM unavailable WHERE target=?", (obj,)).fetchone():
                continue
            old = {r[0] for r in conn.execute("SELECT epoch FROM ephem WHERE target=?", (obj,))}
            missing = [e for e in year["objects"][obj] if e not in old]
            if not missing:
                continue
            batch_size = MAX_TIMES if endpoint.endswith("horizons_file.api") else 56
            for start in range(0, len(missing), batch_size):
                if limit and requests_made >= limit:
                    write_nights(year, conn, output)
                    return False
                epochs = missing[start:start + batch_size]
                try:
                    points, meta = fetch(session, obj, epochs, endpoint)
                except UnavailableTarget as exc:
                    with conn:
                        conn.execute("INSERT OR REPLACE INTO unavailable VALUES (?,?)", (obj, str(exc)))
                    print(index, "of", len(targets), obj, "unavailable", flush=True)
                    break
                with conn:
                    conn.executemany("INSERT OR REPLACE INTO ephem VALUES (?,?,?,?)",
                                     [(obj, epoch, json.dumps(point), json.dumps(meta)) for epoch, point in points])
                requests_made += 1
                done += len(epochs)
                if requests_made == 1 or requests_made % 10 == 0:
                    print(index, "of", len(targets), obj, "requests", requests_made, "epochs", done, flush=True)
                time.sleep(delay)
        write_nights(year, conn, output)
    return True


def write_nights(year, conn, output, ready_only=False):
    if ready_only:
        seen = defaultdict(set)
        for target, epoch in conn.execute("SELECT target,epoch FROM ephem"):
            seen[target].add(epoch)
        unavailable_targets = {r[0] for r in conn.execute("SELECT target FROM unavailable")}
    for night, frames in year["nights"].items():
        path = output / f"{night}.json"
        if ready_only:
            if path.exists():
                continue
            waiting = any(obj not in unavailable_targets and not seen[obj].issuperset(times)
                          for objects in frames.values() for obj, (times, _) in objects.items())
            if waiting:
                continue
        records = {}
        for key, objects in frames.items():
            entries = []
            for obj, (times, approx) in objects.items():
                values = []
                metas = []
                for epoch in times:
                    result = conn.execute("SELECT data,meta FROM ephem WHERE target=? AND epoch=?",
                                          (obj, epoch)).fetchone()
                    if result is None:
                        continue
                    values.append(json.loads(result[0]))
                    metas.append(json.loads(result[1]))
                if len(values) != len(times):
                    unavailable = conn.execute("SELECT error FROM unavailable WHERE target=?", (obj,)).fetchone()
                    status = "unavailable_target" if unavailable else "waiting_ephemeris"
                    entries.append(dict(object_id=obj, horizons_status=status, approx=approx))
                elif any({k:v for k,v in m.items() if k!="api_version"} !=
                         {k:v for k,v in metas[0].items() if k!="api_version"} for m in metas[1:]):
                    entries.append(dict(object_id=obj, horizons_status="orbit_changed_in_exposure", approx=approx))
                else:
                    entries.append(dict(object_id=obj, horizons_status="ok", approx=approx, track=values,
                                        orbit=dict(metas[0], api_version=",".join(sorted({m["api_version"] for m in metas}))),
                                        jd_utc=times))
            records[key] = entries
        dump(path, records)


def main():
    cli = argparse.ArgumentParser()
    sub = cli.add_subparsers(dest="mode", required=True)
    manifest = sub.add_parser("manifest")
    manifest.add_argument("inventory", type=Path)
    manifest.add_argument("screen", type=Path)
    manifest.add_argument("output", type=Path)
    manifest.add_argument("--old", type=Path)
    manifest.add_argument("--nights", nargs="*")
    manifest.add_argument("--override", action="append", default=[])
    manifest.add_argument("--limit", type=int)
    manifest.add_argument("--near-events", type=Path)
    fetch_cli = sub.add_parser("fetch")
    fetch_cli.add_argument("manifest", type=Path)
    fetch_cli.add_argument("db", type=Path)
    fetch_cli.add_argument("output", type=Path)
    fetch_cli.add_argument("--endpoint", default=URL)
    fetch_cli.add_argument("--delay", type=float, default=.3)
    fetch_cli.add_argument("--limit", type=int)
    export = sub.add_parser("export")
    export.add_argument("manifest", type=Path)
    export.add_argument("db", type=Path)
    export.add_argument("output", type=Path)
    export.add_argument("--ready-only", action="store_true")
    args = cli.parse_args()
    if args.mode == "manifest":
        build_manifest(args.inventory, args.screen, args.output, args.limit, args.old,
                       args.nights, args.override, read_json(args.near_events) if args.near_events else None)
    elif args.mode == "fetch":
        complete = fetch_manifest(args.manifest, args.db, args.output, args.endpoint, args.delay, args.limit)
        if not complete:
            print("partial request cache written", file=sys.stderr)
    else:
        args.output.mkdir(parents=True, exist_ok=True)
        with closing(connect(args.db)) as conn:
            write_nights(read_json(args.manifest), conn, args.output, args.ready_only)


if __name__ == "__main__":
    main()
