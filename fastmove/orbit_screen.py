"""Wide-margin ASTORB ephemeris pre-screen. Horizons supplies final positions."""
from __future__ import annotations

import argparse
from collections import defaultdict
from datetime import date
import hashlib
import json
import math
from pathlib import Path

from astropy import units as u
from astropy.coordinates import EarthLocation, get_body_barycentric_posvel, solar_system_ephemeris
from astropy.time import Time
from astropy.utils import iers
from numba import njit
import numpy as np

from inventory import save_json

ARCSEC_PER_RAD = 206264.8062471
AU_PER_LIGHT_DAY = 173.144632674240
K = 0.01720209895
OBLIQUITY = np.deg2rad(84381.448 / 3600)
# Geodetic representation returned by Horizons for MPC 327.
SITE = EarthLocation.from_geodetic(117.575 * u.deg, 40.394203 * u.deg, 0.867449 * u.km)
HORIZONS_SITE = "327"
TIME_BLOCK_DAYS = 30 / 1440
SNOISE_SCREEN = 5
FROZEN_DTYPE = np.dtype([
    ("id", "S22"), ("name", "S22"), ("H", "f8"), ("G", "f8"), ("epoch", "f8"),
    ("a", "f8"), ("e", "f8"), ("inc", "f8"), ("node", "f8"), ("arg", "f8"),
    ("M", "f8"), ("arc_days", "i4"), ("nobs", "i4"), ("ceu_arcsec", "f8"),
    ("orbit_date", "i4"), ("src", "i1"),
])


def float_or_nan(value):
    try:
        return float(value)
    except (ValueError, TypeError):
        return math.nan


def astorb_rows(path):
    epochs = {}
    with path.open("rb") as handle:
        for line_number, line in enumerate(handle, 1):
            try:
                number = line[:6].strip()
                name = line[7:25].strip()
                orbital = [float(line[a:b]) for a, b in
                           ((168, 181), (158, 168), (147, 157), (137, 147), (126, 136), (115, 125))]
                if not (0.0 < orbital[0] < 1e6 and 0 <= orbital[1] < 1):
                    continue
                stamp = line[106:114]
                if stamp not in epochs:
                    epoch_date = date(int(stamp[:4]), int(stamp[4:6]), int(stamp[6:]))
                    epochs[stamp] = (epoch_date - date(1970, 1, 1)).days + 2440587.5
                yield (number or name, name, float_or_nan(line[42:47]), float_or_nan(line[48:53]),
                       epochs[stamp], *orbital, int(line[95:100]), int(line[101:105]),
                       float_or_nan(line[191:198]), int(line[182:190]), 0)
            except ValueError:
                raise ValueError(f"invalid frozen ASTORB record {line_number}: {line[:117]!r}") from None


def prepare(astorb, reference, jpl=None):
    records = np.fromiter(astorb_rows(astorb), dtype=FROZEN_DTYPE)
    if jpl is not None:
        source = json.loads(jpl.read_text())
        index = {k: i for i, k in enumerate(records["id"])}
        extra = []
        for values in source["data"]:
            obj = dict(zip(source["fields"], values, strict=True))
            des = obj["pdes"].encode()
            values = [float_or_nan(obj.get(k)) for k in ("H", "G", "epoch", "a", "e", "i", "om", "w", "ma")]
            if not np.isfinite(values[2:]).all() or not (values[3] > 0 and 0 <= values[4] < 1):
                continue
            if des in index:
                ix = index[des]
                for key, val in zip(("H", "G", "epoch", "a", "e", "inc", "node", "arg", "M"), values):
                    if np.isfinite(val):
                        records[key][ix] = val
                records["src"][ix] = 1
            else:
                extra.append((des, des, *values, int(obj.get("data_arc") or 0),
                              int(obj.get("n_obs_used") or 0), math.nan, 0, 1))
        if extra:
            records = np.concatenate((records, np.array(extra, dtype=FROZEN_DTYPE)))
    a, e = records["a"], records["e"]
    inc, node, arg, anomaly = (np.deg2rad(records[p]) for p in ("inc", "node", "arg", "M"))
    cos_node, sin_node = np.cos(node), np.sin(node)
    cos_inc, sin_inc = np.cos(inc), np.sin(inc)
    cos_arg, sin_arg = np.cos(arg), np.sin(arg)
    p = np.array([cos_node * cos_arg - sin_node * sin_arg * cos_inc,
                  sin_node * cos_arg + cos_node * sin_arg * cos_inc, sin_arg * sin_inc])
    q = np.array([-cos_node * sin_arg - sin_node * cos_arg * cos_inc,
                  -sin_node * sin_arg + cos_node * cos_arg * cos_inc, cos_arg * sin_inc])
    rotation = np.array([[1, 0, 0], [0, np.cos(OBLIQUITY), -np.sin(OBLIQUITY)],
                         [0, np.sin(OBLIQUITY), np.cos(OBLIQUITY)]])
    p, q = rotation @ (a * p), rotation @ (a * np.sqrt(1 - e * e) * q)
    h = np.nan_to_num(records["H"], nan=18.0)
    g = np.clip(np.nan_to_num(records["G"], nan=0.15), 0, 1)
    numeric = np.ascontiguousarray(np.column_stack((p.T, q.T, e, K / a**1.5,
                                                   records["epoch"], anomaly, h, g)))
    reference.mkdir(parents=True, exist_ok=True)
    np.save(reference / "records.npy", records)
    np.save(reference / "elements.npy", numeric)
    with astorb.open("rb") as handle:
        sha = hashlib.file_digest(handle, "sha256").hexdigest()
    save_json(reference / "orbits.json", dict(astorb_sha256=sha, source=str(astorb),
                                               n_orbits=len(records), n_jpl_neo=int(np.sum(records["src"] == 1))))
    print("reference objects", len(records), "JPL-replaced or added", np.sum(records["src"] == 1), flush=True)


@njit(cache=True)
def state(elements, jd):
    px, py, pz, qx, qy, qz, e, n, epoch, initial, _, _ = elements
    mean = (initial + n * (jd - epoch) + math.pi) % (2 * math.pi) - math.pi
    ecc = mean + 0.85 * e * np.sign(mean)
    for _ in range(22):
        sine, cosine = math.sin(ecc), math.cos(ecc)
        delta = (ecc - e * sine - mean) / (1 - e * cosine)
        ecc -= delta
        if abs(delta) < 1e-11:
            break
    sine, cosine = math.sin(ecc), math.cos(ecc)
    factor = n / (1 - e * cosine)
    return (
        px * (cosine - e) + qx * sine, py * (cosine - e) + qy * sine,
        pz * (cosine - e) + qz * sine, factor * (-px * sine + qx * cosine),
        factor * (-py * sine + qy * cosine), factor * (-pz * sine + qz * cosine),
    )


@njit(cache=True)
def prediction(elements, jd, observer, light_times):
    x, y, z, dx, dy, dz = state(elements, jd)
    for _ in range(light_times):
        dist = math.sqrt((x - observer[0])**2 + (y - observer[1])**2 + (z - observer[2])**2)
        x, y, z, dx, dy, dz = state(elements, jd - dist / AU_PER_LIGHT_DAY)
    rel_x, rel_y, rel_z = x - observer[0], y - observer[1], z - observer[2]
    dist = math.sqrt(rel_x**2 + rel_y**2 + rel_z**2)
    sx, sy, sz = rel_x / dist, rel_y / dist, rel_z / dist
    vx, vy, vz = dx - observer[3], dy - observer[4], dz - observer[5]
    radial = sx * vx + sy * vy + sz * vz
    angular = math.sqrt(max(0.0, vx**2 + vy**2 + vz**2 - radial**2)) / dist
    rate = angular * ARCSEC_PER_RAD / 86400
    helio = math.sqrt(x*x + y*y + z*z)
    cos_phase = min(1.0, max(-1.0, (x*sx + y*sy + z*sz) / helio))
    # H-G, using tan(phase/2) without a trigonometric inverse.
    t = math.sqrt((1 - cos_phase) / max(1e-10, 1 + cos_phase))
    phi = ((1 - elements[11]) * math.exp(-3.33 * t**0.63)
           + elements[11] * math.exp(-1.87 * t**1.22))
    mag = elements[10] + 5 * math.log10(helio * dist) - 2.5 * math.log10(max(phi, 1e-20))
    return sx, sy, sz, rate, mag, dist


@njit(cache=True)
def scan(elements, jd, observer, pointings, min_rate, max_mag, span_seconds):
    selected = []
    for idx in range(len(elements)):
        row = elements[idx]
        sx, sy, sz, rate, mag, dist = prediction(row, jd, observer, 0)
        if (dist > 0.07 and rate < min_rate * 0.75) or (dist > 0.012 and mag > max_mag + 1.0):
            continue
        # Angular bounds include movement, light time, and widened Kepler-vs-N-body errors.
        if dist < 0.012:
            allowance = 26.0
        elif dist < 0.05:
            allowance = 8.0
        elif dist < 0.15:
            allowance = 3.0
        else:
            allowance = 0.70
        allowance += min(32.0, rate * (span_seconds + 600) / 3600)
        for cx, cy, cz, radius in pointings:
            if sx*cx + sy*cy + sz*cz >= math.cos(min(85.0, radius + allowance) * math.pi / 180):
                selected.append(idx)
                break
    return selected


@njit(cache=True)
def frame_scan(elements, shortlist, jd, observer, cx, cy, cz, radius, min_rate, max_mag):
    selected = []
    for idx in shortlist:
        sx, sy, sz, rate, mag, dist = prediction(elements[idx], jd, observer, 2)
        if (dist > 0.07 and rate < min_rate * 0.79) or (dist > 0.012 and mag > max_mag + 0.5):
            continue
        if dist < 0.012:
            allowance = 24.0
        elif dist < 0.05:
            allowance = 6.5
        elif dist < 0.15:
            allowance = 2.3
        else:
            allowance = 0.65
        if sx*cx + sy*cy + sz*cz >= math.cos((radius + allowance) * math.pi / 180):
            selected.append((idx, sx, sy, sz, rate, mag, dist))
    return selected


def observer_vectors(jds, kernel, iers_path):
    iers.conf.auto_download = False
    if iers_path is not None:
        iers.earth_orientation_table.set(iers.IERS_A.open(str(iers_path)))
    times = Time(jds, format="jd", scale="utc")
    site_p, site_v = SITE.get_gcrs_posvel(times)
    with solar_system_ephemeris.set(str(kernel)):
        earth_p, earth_v = get_body_barycentric_posvel("earth", times)
        sun_p, sun_v = get_body_barycentric_posvel("sun", times)
    return times.tdb.jd, np.column_stack(
        ((earth_p - sun_p + site_p).xyz.to_value(u.au).T,
         (earth_v - sun_v + site_v).xyz.to_value(u.au/u.day).T))


def screen_night(inventory, target, ref, kernel, iers_path):
    meta = json.loads(inventory.read_text())
    frames = meta["frames"]
    if not frames:
        save_json(target, {})
        return
    records = np.load(ref / "records.npy", mmap_mode="r")
    elements = np.load(ref / "elements.npy", mmap_mode="r")
    blocks = defaultdict(list)
    for index, row in enumerate(frames):
        blocks[int(row["jd_mid"] / TIME_BLOCK_DAYS)].append(index)
    mid_jds = [r["jd_mid"] for r in frames]
    block_centers = [(min(mid_jds[i] for i in group) + max(mid_jds[i] for i in group)) / 2
                     for group in blocks.values()]
    jds, observers = observer_vectors(mid_jds + block_centers, kernel, iers_path)
    speed_thresholds = [2 * r["seeing_arcsec"] / r["exptime"] for r in frames]
    # Magnitude here is only a loose gate. 600+ nm and V colors, bad headers,
    # geometric model differences, and rotational modulation are allowed for.
    v_limits = []
    for row in frames:
        zp, sky = row["ccdzp"], row["skyrms"]
        if zp is None or sky is None or sky <= 0 or zp < 15:
            v_limits.append(23.0)
        else:
            noise_area_sqrt = 3.5449 * row["fwhm_pix"] / 2.35482
            m5 = zp - 2.5 * math.log10(SNOISE_SCREEN * sky * noise_area_sqrt)
            v_limits.append(min(24.0, max(17.5, m5 + 1.8)))
    result = {}
    for j, group in enumerate(blocks.values(), len(frames)):
        directions = list({tuple(frames[i]["center"]) + (frames[i]["half_diag_deg"],) for i in group})
        span = max(abs(mid_jds[i] - block_centers[j - len(frames)]) for i in group) * 86400
        pre = np.asarray(scan(elements, jds[j], observers[j], np.asarray(directions),
                              min(speed_thresholds[i] for i in group), max(v_limits[i] for i in group),
                              span), dtype=np.int64)
        for i in group:
            row = frames[i]
            chosen = frame_scan(elements, pre, jds[i], observers[i], *row["center"],
                                row["half_diag_deg"], speed_thresholds[i], v_limits[i])
            if chosen:
                result[row["key"]] = [
                    [records[idx]["id"].decode(), float(np.rad2deg(np.arctan2(y, x)) % 360),
                     float(np.rad2deg(np.arcsin(z))), rate, mag, dist,
                     "JPL_NEO" if records[idx]["src"] else "ASTORB"]
                    for idx, x, y, z, rate, mag, dist in chosen
                ]
    save_json(target, result)
    print(meta["night"], "frames", len(frames), "with predictions", len(result),
          "predictions", sum(map(len, result.values())), flush=True)


def main():
    cli = argparse.ArgumentParser()
    sub = cli.add_subparsers(dest="mode", required=True)
    catalog = sub.add_parser("prepare")
    catalog.add_argument("astorb", type=Path)
    catalog.add_argument("ref", type=Path)
    catalog.add_argument("--jpl", type=Path)
    scan_nights = sub.add_parser("screen")
    scan_nights.add_argument("inventory", type=Path)
    scan_nights.add_argument("out", type=Path)
    scan_nights.add_argument("ref", type=Path)
    scan_nights.add_argument("kernel", type=Path)
    scan_nights.add_argument("--iers", type=Path)
    scan_nights.add_argument("--nights", nargs="*")
    args = cli.parse_args()
    if args.mode == "prepare":
        prepare(args.astorb, args.ref, args.jpl)
        return
    args.out.mkdir(parents=True, exist_ok=True)
    for night in args.nights or [p.stem for p in sorted(args.inventory.glob("*.json"))]:
        target = args.out / f"{night}.json"
        if not target.exists():
            screen_night(args.inventory / f"{night}.json", target, args.ref, args.kernel, args.iers)


if __name__ == "__main__":
    main()
