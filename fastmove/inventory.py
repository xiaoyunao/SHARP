"""Inventory actual Xinglong exposures and read calibrated per-image metadata."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import date, datetime, timedelta, timezone
import gzip
import json
import math
from pathlib import Path
import re

from astropy.io import fits


START = "20251115"
END = "20261115"
UNIX_JD = 2440587.5
SUFFIX = re.compile(r"(?:_img_cat|_cat|_img)?\.fits(?:\.gz|\.fz)?$", re.I)
AUXILIARY = re.compile(r"_(flg|gaia|bkg|mask|seg|sex|psf|wht|var|weight)(?:[_.].*)?$", re.I)
NUMERIC = ("FWHM", "SEEING", "SKYMAG", "SKY", "SKYRMS", "CCDZP", "CCDZPRMS",
           "PIXSCAL1", "PIXSCAL2", "GAIN", "RDNOISE", "SATURATE", "AIRMASS",
           "RA_RMS", "DEC_RMS", "WCS_S", "N_WCS")


def save_json(path, data):
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w") as handle:
        json.dump(data, handle, allow_nan=False, separators=(",", ":"))
    temporary.replace(path)


def getnum(header, key):
    value = header.get(key)
    try:
        n = float(value)
        return n if math.isfinite(n) else None
    except (TypeError, ValueError):
        return None


def utc_jd(value):
    stamp = datetime.fromisoformat(str(value).replace("Z", "+00:00"))
    return stamp.replace(tzinfo=stamp.tzinfo or timezone.utc).timestamp() / 86400 + UNIX_JD


def indexed(directory, science_only=False):
    result = {}
    for path in sorted(directory.glob("*fits*")):
        if not path.is_file() or not SUFFIX.search(path.name):
            continue
        key = SUFFIX.sub("", path.name)
        if science_only and not key.startswith("OBJ_"):
            continue
        if key.startswith(("start_", "BIAS", "DARK", "FLAT", "OBJ_test_")) or AUXILIARY.search(key):
            continue
        if key in result:
            # Prefer the uncompressed copy when both encodings are archived.
            current = result[key]
            if current.name.endswith(".fits"):
                continue
            if not path.name.endswith(".fits"):
                raise ValueError(f"duplicate exposure key: {path}, {current}")
        result[key] = path
    return result


def next_header(handle):
    blocks = []
    while True:
        block = handle.read(2880)
        if len(block) != 2880:
            raise OSError("short FITS header")
        blocks.append(block)
        if any(block[i:i+8] == b"END     " for i in range(0, 2880, 80)):
            return fits.Header.fromstring(b"".join(blocks).decode("ascii"))


def get_header(path, image):
    # Gzip's seek-to-end decompresses the complete file. Most L1 frames are
    # 300 MB, so read the short FITS headers directly for the metadata pass.
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as stream:
        for _ in range(4):
            h = next_header(stream)
            axes = h.get("NAXIS", 0)
            typ = h.get("XTENSION", "").strip()
            if image and axes == 2 and (typ in ("", "IMAGE") or h.get("ZIMAGE")):
                if h.get("ZIMAGE"):
                    with fits.open(path) as hdus:
                        return next(x.header for x in hdus if isinstance(x, fits.CompImageHDU))
                return h
            if not image and typ == "BINTABLE":
                return h
            items = math.prod(h.get(f"NAXIS{i}", 0) for i in range(1, axes + 1)) if axes else 0
            size = (items + h.get("PCOUNT", 0)) * h.get("GCOUNT", 1) * abs(h["BITPIX"]) // 8
            stream.seek(math.ceil(size / 2880) * 2880, 1)
    raise ValueError(f"missing {'image' if image else 'L2 table'} in {path}")


def frame_metadata(key, image_path, cat_path, raw_path):
    h = get_header(image_path, image=True)
    cat = get_header(cat_path, image=False) if cat_path is not None else None
    combined = h.copy()
    if cat is not None:
        for k in NUMERIC + ("FILTER",):
            if k not in combined and k in cat:
                combined[k] = cat[k]
    stamp = h.get("EXPSTA", h.get("DATE-OBS"))
    mjd = getnum(h, "MJD")
    normalized_start = False
    try:
        start = utc_jd(stamp) if stamp else mjd + 2400000.5
    except ValueError:
        hit = re.search(r":60(?:\.(\d+))?$", str(stamp))
        if not hit or mjd is None:
            raise
        replacement = ":59" + (("." + hit[1]) if hit[1] else "")
        normalized = utc_jd(stamp[:hit.start()] + replacement) + 1/86400
        if abs((normalized - mjd - 2400000.5)*86400) > .02:
            raise ValueError("malformed start does not agree with header MJD")
        start = normalized
        normalized_start = True
    nominal = getnum(h, "EXPOSURE") or getnum(h, "EXPTIME")
    end_stamp = h.get("EXPEND")
    if end_stamp and stamp:
        end = utc_jd(end_stamp)
        time_source = "EXPSTA/EXPEND" if "EXPSTA" in h else "DATE-OBS/EXPEND"
    else:
        end = start + nominal / 86400
        time_source = "start+EXPOSURE"
    exposure = (end - start) * 86400
    if normalized_start:
        requested = getnum(h, "EXPREQ")
        if requested is None or abs(exposure-requested) > max(.025, .005*requested):
            raise ValueError("rolled-over start inconsistent with requested exposure")
        time_source = "EXPSTA normalized using MJD; EXPEND checked against EXPREQ"
    if exposure <= 0 or (not normalized_start and nominal and abs(exposure - nominal) > max(0.2, 0.01 * nominal)):
        raise ValueError(f"inconsistent exposure timing: {start}, {end}, {nominal}")
    ra = getnum(h, "CEN_RA")
    dec = getnum(h, "CEN_DEC")
    if ra is None or dec is None:
        ra, dec = getnum(h, "CRVAL1"), getnum(h, "CRVAL2")
    if ra is None or dec is None or not all(h.get(f"CTYPE{axis}") for axis in (1, 2)):
        raise ValueError("meridian/center or celestial WCS missing")
    scale = getnum(h, "PIXSCAL1")
    scale_y = getnum(h, "PIXSCAL2") or scale
    if not scale or not scale_y:
        cols = ((getnum(h, "CD1_1"), getnum(h, "CD2_1")),
                (getnum(h, "CD1_2"), getnum(h, "CD2_2")))
        scale, scale_y = (math.hypot(*col) * 3600 for col in cols)
    meta = {key.lower(): getnum(combined, key) for key in NUMERIC}
    fwhm = meta["fwhm"] or (meta["seeing"] / math.sqrt(scale * scale_y) if meta["seeing"] else None)
    if fwhm is None or not 0.5 <= fwhm <= 50:
        raise ValueError(f"missing or unusable FWHM: {fwhm}")
    radians = math.pi / 180
    ra, dec = ra * radians, dec * radians
    center = (math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec))
    nx, ny = h["NAXIS1"], h["NAXIS2"]
    half_diag = math.hypot(nx * scale, ny * scale_y) / 7200
    if "CEN_RA" not in h:
        half_diag *= 1.5
    return dict(meta, key=key, path=str(image_path), l2=str(cat_path) if cat_path else "",
                raw=str(raw_path) if raw_path else "", filename=image_path.name,
                jd_start=start, jd_mid=(start + end) / 2, jd_end=end, exptime=exposure,
                start_utc=(datetime.fromtimestamp((start-UNIX_JD)*86400, timezone.utc).isoformat(timespec="milliseconds")
                           if normalized_start else str(stamp or "")), end_utc=str(end_stamp or ""), time_source=time_source,
                start_utc_header=str(stamp or ""), exposure_header_seconds=nominal,
                filter=str(combined.get("FILTER", "")).strip(), nx=nx, ny=ny,
                fwhm_pix=fwhm, seeing_arcsec=fwhm * math.sqrt(scale * scale_y),
                scale_header=scale, scale_y_header=scale_y, center=center, half_diag_deg=half_diag,
                center_ra_deg=ra / radians, center_dec_deg=dec / radians,
                header_site=str(h.get("OBSERVAT", "")), header_lon=getnum(h, "OBSLON"),
                header_lat=getnum(h, "OBSLAT"), header_alt=getnum(h, "OBSALT"),
                loc_alt=getnum(h, "TEL_ALT"), image_type=str(h.get("IMAGETYP", "")))


def inventory_night(night, processed_root, raw_root, out):
    report = out / f"{night}.json"
    if report.exists():
        return
    processed = processed_root / night
    raw = raw_root / night
    raw_files = indexed(raw / "OBJ", science_only=True)
    raw_files.update(indexed(raw, science_only=True))
    once = indexed(processed / "L1")
    cats = indexed(processed / "L2")
    invalid = (processed / "ASTEROID_DATA_INVALID.json").exists()
    frames = []
    errors = []
    excluded_frames = []
    if not invalid:
        for key, path in once.items():
            try:
                meta = frame_metadata(key, path, cats.get(key), raw_files.get(key))
                if meta["image_type"].upper() in {"BIAS", "DARK", "FLAT"}:
                    continue
                if meta["wcs_s"] not in (None, 0):
                    excluded_frames.append([key, f"WCS_S={meta['wcs_s']}"])
                    continue
                frames.append(meta)
            except (ValueError, TypeError, KeyError, OSError) as exc:
                errors.append([key, str(exc)])
    status = ("declared_invalid" if invalid else "available" if frames else
              "unprocessed_science" if raw_files or once or cats else "no_science_files")
    save_json(report, dict(night=night, status=status, n_raw=len(raw_files), n_l1=len(once),
                           n_l2=len(cats), raw_without_l1=sorted(raw_files.keys() - once.keys()),
                           l2_without_l1=sorted(cats.keys() - once.keys()),
                           l1_without_l2=sorted(once.keys() - cats.keys()), frames=frames,
                           excluded=excluded_frames, errors=errors))
    print(night, status, f"raw={len(raw_files)} L1={len(once)} L2={len(cats)} usable={len(frames)} errors={len(errors)}",
          flush=True)


def nights_between(start, end):
    first, last = date.fromisoformat(start), date.fromisoformat(end)
    for offset in range((last - first).days + 1):
        yield (first + timedelta(days=offset)).strftime("%Y%m%d")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("--start", default=START)
    parser.add_argument("--end", default=END)
    parser.add_argument("--processed", type=Path, default=Path("/processed1"))
    parser.add_argument("--raw", type=Path, default=Path("/raw1"))
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    nights = list(nights_between(args.start, args.end))
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        tasks = [pool.submit(inventory_night, night, args.processed, args.raw, args.out) for night in nights]
        for future in tasks:
            future.result()


if __name__ == "__main__":
    main()
