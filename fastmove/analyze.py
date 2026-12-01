"""Extract and measure image-supported trails from cached Xinglong ephemerides."""
from __future__ import annotations

import argparse
from collections import Counter
import gzip
import json
import math
from pathlib import Path
import re
import warnings

from astropy.io import fits
from astropy.wcs import FITSFixedWarning, NoConvergence, WCS
import numpy as np
from scipy.optimize import root

from inventory import get_header, next_header, save_json
from trail import asteroid_identification, cutout, cutout_labels, magnitude_at_flux, measure, stamp_geometry

warnings.filterwarnings("ignore", category=FITSFixedWarning)
ARCSEC = 180 / math.pi * 3600
MAX_POS_3SIG = 20.0
WCS_FLOOR_ARCSEC = 1.2
BITPIX = {8:"u1", 16:">i2", 32:">i4", 64:">i8", -32:">f4", -64:">f8"}


def arcsec_separations(radec):
    r, d = np.deg2rad(radec).T
    x = np.column_stack((np.cos(d)*np.cos(r), np.cos(d)*np.sin(r), np.sin(d)))
    return ARCSEC * np.arctan2(np.linalg.norm(np.cross(x[1:], x[:-1]), axis=1),
                              np.sum(x[1:]*x[:-1], axis=1))


def photometric_depth(meta, fwhm, trail_length):
    if not (meta["skyrms"] and meta["skyrms"] > 0):
        return None, None
    sigma = fwhm / 2.35482
    sigma_point = float(meta["skyrms"] * (4*np.pi*sigma**2)**.5)
    # Gaussian PSF convolved with a normalized line. Integral of the squared
    # template relative to a point template, for white-noise pre-screen only.
    q = trail_length / (2 * sigma)
    ratio = (math.sqrt(math.pi) * q * math.erf(q) + math.expm1(-q*q)) / (q*q) if q > 1e-4 else 1
    return (magnitude_at_flux(meta["ccdzp"], sigma_point, 5),
            magnitude_at_flux(meta["ccdzp"], sigma_point / math.sqrt(ratio), 5))


def tangent_residual(radec, origin):
    error = np.array(radec) - origin
    error[...,0] = ((error[...,0]+180) % 360 - 180) * np.cos(np.deg2rad(origin[1]))
    return error


def forward_inverse(wcs, radec, dimensions):
    center = np.array(dimensions) / 2 - .5
    center_sky, east_step, north_step = wcs.all_pix2world([center,center+[1,0],center+[0,1]],0)
    deriv = tangent_residual([east_step,north_step],center_sky).T
    seeds = center + tangent_residual(radec,center_sky) @ np.linalg.inv(deriv).T
    solutions = []
    for wanted, seed in zip(radec,seeds,strict=True):
        def residual(pix):
            return tangent_residual(wcs.all_pix2world([pix],0)[0],wanted)
        outcome = root(residual,seed,options={"xtol":2e-6,"maxfev":40})
        if not np.isfinite(outcome.x).all() or np.max(np.abs(outcome.fun))*3600 > .035:
            return None
        solutions.append(outcome.x)
    return np.array(solutions)


def geometry(frame, prediction, wcs, depth_gate=True):
    if prediction["horizons_status"] != "ok":
        return prediction["horizons_status"], None
    track = prediction["track"]
    mid = track[len(track)//2]
    if any(p["smaa_3sig_arcsec"] is None or p["smia_3sig_arcsec"] is None for p in track):
        return "no_orbit_covariance", None
    major = max(p["smaa_3sig_arcsec"] for p in track)
    if major > MAX_POS_3SIG or major < 0:
        return "orbit_uncertain", None

    radec = np.array([[p["ra_deg"], p["dec_deg"]] for p in track])
    r, d = radec[len(radec)//2]
    xyz = [math.cos(math.radians(d))*math.cos(math.radians(r)),
           math.cos(math.radians(d))*math.sin(math.radians(r)),math.sin(math.radians(d))]
    angular = math.degrees(math.acos(np.clip(float(np.dot(xyz,frame["center"])), -1, 1)))
    sky_len = float(np.sum(arcsec_separations(radec)))
    if angular > frame["half_diag_deg"] + .5 + sky_len / 7200:
        return "outside_sky_cone", None
    cos_dec = math.cos(math.radians(d))
    if cos_dec < 1e-4:
        return "pole_wcs", None
    probes = [[r, d], [(r + 1 / (3600 * cos_dec)) % 360, d], [r, d + 1 / 3600]]
    coords = np.concatenate((radec, probes))
    try:
        pix = wcs.all_world2pix(coords, 0, quiet=False, detect_divergence=True)
    except (ValueError, NoConvergence):
        try:
            pix = forward_inverse(wcs, coords, (frame["nx"],frame["ny"]))
        except (ValueError, np.linalg.LinAlgError):
            pix = None
    if pix is None or not np.isfinite(pix).all():
        return "unusable_wcs_inverse", None
    path, probe = pix[:len(radec)], pix[len(radec):]

    middle = len(path)//2
    center = path[middle]
    width, height = frame["nx"], frame["ny"]
    motion = np.diff(path, axis=0)
    trails = np.linalg.norm(motion, axis=1)
    trail_pix = float(np.sum(trails))
    if (np.max(path[:,0]) < -5 or np.min(path[:,0]) > width+4
            or np.max(path[:,1]) < -5 or np.min(path[:,1]) > height+4):
        return "outside_l1", None
    if not np.isfinite(trail_pix):
        return "unusable_wcs", None

    deriv = (probe[1:] - probe[0]).T
    det = np.linalg.det(deriv)
    if not np.isfinite(det) or not .03 < abs(det) < 12:
        return "unusable_wcs", None
    pix_scale = float(1 / np.sqrt(abs(det)))
    if sky_len <= 0:
        return "short_trail", None
    scale_along = sky_len / max(trail_pix, 1e-10)
    fwhm = frame["fwhm_pix"]
    if trail_pix <= 2 * fwhm:
        return "short_trail", None

    east = mid["inertial_east_arcsec_hr"]
    north = mid["inertial_north_arcsec_hr"]
    rate_mid = float(np.hypot(east, north) / 3600) if east is not None and north is not None else None
    angle = math.degrees(math.atan2(east, north)) % 360 if rate_mid is not None else None
    header_star, header_trail = photometric_depth(frame, fwhm, trail_pix)
    # H-G V is not the observed filter, and near-Earth light curves can be large.
    if depth_gate and header_trail is not None and mid["vmag"] is not None and mid["vmag"] > header_trail + 1.7:
        return "predicted_fainter_than_frame", None
    wcs_terms = [frame[k] or 0 for k in ("ra_rms", "dec_rms")]
    orbit_radius = math.hypot(major, max(WCS_FLOOR_ARCSEC, 3*max(wcs_terms)))
    # A circle enclosing the full formal 3-sigma ellipse also admits a WCS floor.
    pixel_cov = (orbit_radius**2) * (deriv @ deriv.T) + .60**2 * np.eye(2)
    inverse = np.linalg.inv(pixel_cov)
    radius = float(math.sqrt(float(np.max(np.linalg.eigvalsh(pixel_cov)))))
    bounds = stamp_geometry(path, radius, fwhm, width, height)
    if bounds is None:
        return "detector_edge_or_oversize", None
    apx_ra, apx_dec, apx_rate, apx_mag, apx_distance, apx_source = prediction["approx"]
    path_info = dict(
        jd_start_utc=frame["jd_start"], jd_mid_utc=frame["jd_mid"], jd_end_utc=frame["jd_end"],
        mjd_start_utc=frame["jd_start"]-2400000.5, mjd_mid_utc=frame["jd_mid"]-2400000.5,
        mjd_end_utc=frame["jd_end"]-2400000.5,
        x_ephem_0based=float(center[0]), y_ephem_0based=float(center[1]),
        ra_start_deg=float(radec[0,0]), dec_start_deg=float(radec[0,1]),
        ra_end_deg=float(radec[-1,0]), dec_end_deg=float(radec[-1,1]),
        x_start_0based=float(path[0,0]), y_start_0based=float(path[0,1]),
        x_end_0based=float(path[-1,0]), y_end_0based=float(path[-1,1]),
        speed_arcsec_s=sky_len / frame["exptime"], speed_mid_arcsec_s=rate_mid,
        speed_east_arcsec_s=(east/3600 if east is not None else None),
        speed_north_arcsec_s=(north/3600 if north is not None else None), motion_pa_deg=angle,
        speed_endpoint_error_bound_arcsec_s=(track[0]["smaa_3sig_arcsec"]+track[-1]["smaa_3sig_arcsec"])/frame["exptime"],
        trail_length_arcsec=sky_len, trail_length_pix=trail_pix, trail_length_over_fwhm=trail_pix/fwhm,
        pixel_scale_arcsec=pix_scale, pixel_scale_along_arcsec=scale_along,
        angular_speed_threshold_arcsec_s=2*fwhm*scale_along/frame["exptime"],
        max_smaa_over_exposure_arcsec=major, wcs_search_radius_arcsec=orbit_radius,
        search_radius_pix=radius, frame_star_limiting_mag_5sigma=header_star,
        frame_trail_limiting_mag_5sigma=header_trail, approx_ra_deg=apx_ra,
        approx_dec_deg=apx_dec, approx_speed_arcsec_s=apx_rate, approx_vmag=apx_mag,
        approx_range_au=apx_distance, prescreen_source=apx_source)
    return "examine", (path, radius, inverse, bounds, dict(mid, **path_info))


def read_regions(stream, h, bounds):
    nx, ny = h["NAXIS1"], h["NAXIS2"]
    dtype = np.dtype(BITPIX[h["BITPIX"]])
    origin = stream.tell()
    regions = {}
    for box in sorted(bounds, key=lambda b: b[1]):
        x0, y0, x1, y1 = box
        stream.seek(origin + y0 * nx * dtype.itemsize)
        raw = stream.read((y1-y0) * nx * dtype.itemsize)
        values = np.frombuffer(raw, dtype=dtype).reshape(y1-y0, nx)[:, x0:x1]
        if h.get("BSCALE", 1) != 1 or h.get("BZERO", 0) != 0 or "BLANK" in h:
            data = values.astype(np.float32) * h.get("BSCALE", 1) + h.get("BZERO", 0)
            if "BLANK" in h:
                data[values == h["BLANK"]] = np.nan
            regions[box] = data
        else:
            regions[box] = values.astype(np.float32)
    size = nx * ny * dtype.itemsize
    stream.seek(origin + math.ceil(size / 2880) * 2880)
    return regions


def standard_image_sections(path, bounds):
    with fits.open(path, memmap=False, lazy_load_hdus=True) as hdus:
        image = next(i for i, h in enumerate(hdus) if h.header.get("NAXIS") == 2
                     and isinstance(h, (fits.PrimaryHDU, fits.ImageHDU, fits.CompImageHDU)))
        masks = [h for h in hdus[image+1:] if h.header.get("EXTNAME", "").upper() in {"FLG","BAD","MASK","DQ"}]
        sections = {box: np.array(hdus[image].section[y0:y1,x0:x1], dtype=np.float32)
                    for box in bounds for x0,y0,x1,y1 in [box]}
        flags = {box: np.array(masks[0].section[y0:y1,x0:x1])
                 for box in bounds for x0,y0,x1,y1 in [box]} if masks else {}
        return sections, flags


def image_sections(path, bounds):
    # The Schmidt MEF layout is empty primary, SCI image, then FLG of the
    # same dimensions. Stream gzip content once and retain only stamps.
    if path.suffix == ".fz":
        return standard_image_sections(path, bounds)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as stream:
        primary = next_header(stream)
        if primary["NAXIS"] == 0:
            science = next_header(stream)
        else:
            science = primary
        if science.get("NAXIS") != 2 or science.get("XTENSION", "").strip() not in ("","IMAGE"):
            return standard_image_sections(path, bounds)
        pixels = read_regions(stream, science, bounds)
        masks = {}
        # The final padded data block can end exactly at EOF.
        if stream.peek(1):
            flag = next_header(stream)
            if (flag.get("EXTNAME", "").upper() in {"FLG","BAD","MASK","DQ"}
                    and flag.get("NAXIS") == 2
                    and flag.get("NAXIS1") == science["NAXIS1"]
                    and flag.get("NAXIS2") == science["NAXIS2"]):
                masks = read_regions(stream, flag, bounds)
    return pixels, masks


def clean_scalar(value):
    if np.ma.is_masked(value):
        return None
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace").strip()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    if isinstance(value, np.ndarray):
        return [clean_scalar(item) for item in value]
    return value


def source_matches(table, x, y, fwhm, length, target_pa):
    if table is None:
        return "l2_missing_or_unreadable", []
    names = table.dtype.names
    if "X_Win" not in names or "Y_Win" not in names:
        return "l2_position_columns_missing", []
    px, py = np.asarray(table["X_Win"]) - 1, np.asarray(table["Y_Win"]) - 1
    dist = np.hypot(px - x, py - y)
    nearby = np.flatnonzero(dist < max(1.25*fwhm, 0.15*length))
    if not len(nearby):
        return "no_l2_source_at_trail_center", []
    nearby = nearby[np.argsort(dist[nearby])]
    linked = []
    for idx in nearby:
        row = {n:clean_scalar(table[n][idx]) for n in names}
        elong = row.get("AB")
        pa = row.get("PA")
        if elong is None and row.get("A") and row.get("B"):
            elong = row["A"] / row["B"]
        # The L2 PA is SExtractor THETA_WORLD, counted from RA toward Dec.
        world_pa = 90 - target_pa if target_pa is not None else None
        angle = abs((pa - world_pa + 90) % 180 - 90) if pa is not None and world_pa is not None else None
        locally_elongated = elong is not None and elong >= 1.22
        flag_fields = [row.get(n) for n in ("Flag", "Flag_ISO", "Flag_ISO_Num") if n in row]
        clean_l2 = all(f == 0 for f in flag_fields)
        linked.append(dict(association_offset_pix=float(dist[idx]), elongation=elong,
                           pa_residual_deg=angle, shape_matches=locally_elongated and
                           (angle is None or angle < 28), l2_flags_clean=clean_l2, photometry=row))
    n_good = sum(row["shape_matches"] for row in linked)
    if n_good == 1:
        return "l2_associated" if next(row for row in linked if row["shape_matches"])["l2_flags_clean"] else "l2_associated_flagged", linked
    return "ambiguous_l2" if n_good > 1 else "nearby_l2_only", linked


def image_wcs(path):
    return WCS(get_header(path, image=True), naxis=2).celestial


def run_frame(night, meta, rows, out):
    good = []
    audit = []
    wcs = image_wcs(Path(meta["path"]))
    for row in rows:
        status, selected = geometry(meta, row, wcs)
        if status == "examine":
            good.append((row, selected))
        else:
            audit.append(dict(key=meta["key"], object_id=row["object_id"], status=status))
    if not good:
        return [], audit
    image_path = Path(meta["path"])
    rectangles = {g[3] for _, g in good}
    science, mask = image_sections(image_path, rectangles)
    table = None
    if meta["l2"]:
        try:
            with fits.open(meta["l2"], memmap=False) as hdu:
                table = next(ext.data for ext in hdu if isinstance(ext, fits.BinTableHDU))
        except (ValueError, OSError, StopIteration):
            pass
    detected = []
    png_dir, fits_dir = (out / "cutouts" / night, out / "cutout_fits" / night)
    for row, (path, radius, matrix, limits, track_info) in good:
        x0, y0, _, _ = limits
        patch = science[limits]
        flags = mask.get(limits)
        valid = np.isfinite(patch)
        saturated = meta["saturate"]
        if saturated and saturated > 0:
            valid &= patch < saturated * .995
        if flags is not None:
            valid &= flags == 0
        if not np.any(valid):
            audit.append(dict(key=meta["key"], object_id=row["object_id"], status="masked_or_outside"))
            continue
        shifted_path = path - [x0, y0]
        try:
            fit, signal = measure(patch, valid, shifted_path, meta["fwhm_pix"], matrix, radius,
                                   meta["ccdzp"], gain=meta["gain"], header_sigma=meta["skyrms"])
        except (ValueError, np.linalg.LinAlgError) as exc:
            audit.append(dict(key=meta["key"], object_id=row["object_id"], status="unfit_background", detail=str(exc)))
            continue
        status = fit["status"]
        audit_row = dict(key=meta["key"], object_id=row["object_id"], status=status,
                         vmag=track_info["vmag"], speed_arcsec_s=track_info["speed_arcsec_s"],
                         trail_length_pix=track_info["trail_length_pix"], **{k: v for k,v in fit.items() if k!="status"})
        audit.append(audit_row)
        if status != "detected":
            continue
        pix = [fit["x"] + x0, fit["y"] + y0]
        measured_ra, measured_dec = wcs.all_pix2world([pix], 0)[0]
        row_id = f'{night}_{meta["key"]}_{re.sub("[^A-Za-z0-9-]+", "_", row["object_id"])}'
        l2_status, associations = source_matches(table, *pix, meta["fwhm_pix"],
                                                  track_info["trail_length_pix"],
                                                  track_info["motion_pa_deg"])
        primary_l2 = next((m["photometry"] for m in associations if m["shape_matches"]), {}) if l2_status.startswith("l2_associated") else {}
        exposure = {k:v for k,v in meta.items() if k not in {"key","path","l2","raw","filename","center"}}
        if not exposure["filter"] and table is not None and len(table) and "FILTER" in table.dtype.names:
            exposure["filter"] = str(clean_scalar(table["FILTER"][0])).strip()
        identity = asteroid_identification(row["object_id"], row["orbit"].get("horizons_name"))
        labels = cutout_labels(row["object_id"], identity, night,
                               track_info["trail_length_pix"], fit["snr"], meta["filename"],
                               exposure["filter"], meta["start_utc"])
        png_dir.mkdir(parents=True, exist_ok=True)
        fits_dir.mkdir(parents=True, exist_ok=True)
        png_file = png_dir / (row_id + ".png")
        fits_file = fits_dir / (row_id + ".fits")
        size = cutout(signal, valid, fit, path, wcs, (x0,y0), png_file, fits_file, labels)
        result = dict(candidate_id=row_id, object_id=row["object_id"], night=night, exposure_key=meta["key"],
                      filename=meta["filename"], l1_path=meta["path"], l2_path=meta["l2"], raw_path=meta["raw"],
                      cutout_png=str(png_file.relative_to(out)), cutout_fits=str(fits_file.relative_to(out)),
                      cutout_size_pix=size, fit_ra_deg=float(measured_ra), fit_dec_deg=float(measured_dec),
                      fit_x_0based=float(pix[0]), fit_y_0based=float(pix[1]),
                      pixel_mask_available=flags is not None, l2_status=l2_status,
                      l2_association_count=len(associations), l2_row=primary_l2,
                      l2_associations=associations, orbit=row["orbit"], ephemeris=track_info,
                      exposure=exposure,
                      fit_fit={k:v for k,v in fit.items() if k not in {"x","y","status"}})
        detected.append(result)
    return detected, audit


def run_night(inventory, exact, out, result_path, shard_index=0, shard_count=1):
    frame_report = json.loads(inventory.read_text())
    forecast = json.loads(exact.read_text())
    frames = frame_report["frames"]
    if shard_count > 1:
        keys = {f["key"] for i,f in enumerate(f for f in frames if f["key"] in forecast)
                if i % shard_count == shard_index}
        frames = [f for f in frames if f["key"] in keys]
        forecast = {key: rows for key,rows in forecast.items() if key in keys}
    accepted, outcomes = [], []
    for frame in frames:
        rows = forecast.get(frame["key"], [])
        if not rows:
            continue
        try:
            detected, audit = run_frame(frame_report["night"], frame, rows, out)
        except (ValueError, OSError, KeyError, RuntimeError, IndexError) as exc:
            outcomes.extend(dict(key=frame["key"], object_id=row["object_id"], status="analysis_error",
                                 detail=str(exc)) for row in rows)
            continue
        accepted.extend(detected)
        outcomes.extend(audit)
    counts = dict(Counter(row["status"] for row in outcomes))
    if len(outcomes) != sum(map(len, forecast.values())):
        raise ValueError("missing exposure outcomes")
    save_json(result_path, dict(night=frame_report["night"], accepted=accepted, audit=outcomes, counts=counts))
    print(frame_report["night"], len(frames), "frames;", counts, flush=True)


def combine_shards(out, night, exact, shard_count):
    expected = json.loads(exact.read_text())
    expected_pairs = sorted((key,r["object_id"]) for key,rows in expected.items() for r in rows)
    accepted, audit = [], []
    for n in range(shard_count):
        part = out/"shards"/night/f"{n:03}.json"
        report = json.loads(part.read_text())
        accepted.extend(report["accepted"])
        audit.extend(report["audit"])
    received_pairs = sorted((r["key"], r["object_id"]) for r in audit)
    if expected_pairs != received_pairs:
        raise ValueError("combined shards do not cover the exposure-target predictions")
    accepted.sort(key=lambda r:(r["exposure_key"],r["object_id"]))
    counts = dict(Counter(row["status"] for row in audit))
    save_json(out/"nightly"/f"{night}.json",dict(night=night,accepted=accepted,audit=audit,counts=counts))
    print(night,"combined",shard_count,"shards;",counts,flush=True)


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("inventory", type=Path)
    cli.add_argument("ephemerides", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--nights", nargs="*")
    cli.add_argument("--shard-count", type=int, default=1)
    cli.add_argument("--shard-index", type=int, default=0)
    cli.add_argument("--combine-shards", action="store_true")
    args = cli.parse_args()
    if not 0 <= args.shard_index < args.shard_count:
        cli.error("shard index outside shard count")
    results = args.out / "nightly"
    results.mkdir(parents=True, exist_ok=True)
    for night in args.nights or [p.stem for p in sorted(args.ephemerides.glob("????????.json"))]:
        exact = args.ephemerides / f"{night}.json"
        if args.combine_shards:
            combine_shards(args.out, night, exact, args.shard_count)
            continue
        dest = results / f"{night}.json"
        if args.shard_count > 1:
            dest = args.out / "shards" / night / f"{args.shard_index:03}.json"
            dest.parent.mkdir(parents=True,exist_ok=True)
        if not dest.exists():
            run_night(args.inventory / f"{night}.json", exact, args.out, dest,
                      args.shard_index, args.shard_count)



if __name__ == "__main__":
    main()
