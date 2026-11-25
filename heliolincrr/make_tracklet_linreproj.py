#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os
import glob
import argparse
import math
from bisect import bisect_right
import numpy as np
import warnings
from pathlib import Path

import astropy.units as u
from astropy.table import Table, vstack
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from astropy.wcs import FITSFixedWarning
from astropy.io.fits.verify import VerifyWarning
from astropy.time import Time
from heliolincrr.catalog_quality import clean_flags

warnings.simplefilter("ignore", FITSFixedWarning)
warnings.simplefilter("ignore", VerifyWarning)

try:
    from reproject import reproject_interp
    _HAS_REPROJECT = True
except Exception:
    _HAS_REPROJECT = False

try:
    from scipy.ndimage import binary_erosion
    from scipy.ndimage import generate_binary_structure, iterate_structure
    _HAS_SCIPY = True
except Exception:
    _HAS_SCIPY = False

# ============================================================
# WCS linearization: remove distortion keywords (SIP/TPV/DIS/PV)
# ============================================================

def linearize_wcs_header(hdr_in):
    """
    Return a COPY of header with distortion-related keywords removed.
    Force CTYPE to TAN (e.g., TPV->TAN, SIP->TAN).
    Intended for robust reproject of coverage masks only.
    """
    hdr = hdr_in.copy()

    # Force TAN in CTYPE (common: -TPV or -SIP)
    ctype1 = hdr.get("CTYPE1", "")
    ctype2 = hdr.get("CTYPE2", "")
    if isinstance(ctype1, str):
        hdr["CTYPE1"] = ctype1.replace("-TPV", "-TAN").replace("-SIP", "-TAN")
    if isinstance(ctype2, str):
        hdr["CTYPE2"] = ctype2.replace("-TPV", "-TAN").replace("-SIP", "-TAN")

    # Remove SIP distortion keywords, PV, and DIS families
    sip_prefixes = ("A_", "B_", "AP_", "BP_")
    sip_exact = ("A_ORDER", "B_ORDER", "AP_ORDER", "BP_ORDER")
    pv_prefixes = ("PV1_", "PV2_")
    dis_prefixes = ("CPDIS", "DPDIS", "CQDIS", "DQDIS", "DIS", "D2IM", "WAT")

    keys = list(hdr.keys())
    for k in keys:
        if k is None:
            continue
        kk = str(k).strip()
        if kk in sip_exact:
            try:
                del hdr[kk]
            except Exception:
                pass
            continue
        if kk.startswith(sip_prefixes) or kk.startswith(pv_prefixes) or kk.startswith(dis_prefixes):
            try:
                del hdr[kk]
            except Exception:
                pass

    return hdr


# ============================================================
# Catalog reading
# ============================================================

def read_l2_catalog(fn):
    tab = Table.read(fn)
    tab = tab[clean_flags(tab)]

    # choose RA/Dec columns
    if "RA_Win" in tab.colnames and "DEC_Win" in tab.colnames:
        ra_col, dec_col = "RA_Win", "DEC_Win"
    elif "RA_PSF" in tab.colnames and "DEC_PSF" in tab.colnames:
        ra_col, dec_col = "RA_PSF", "DEC_PSF"
    else:
        ra_col, dec_col = "A", "B"

    keep = ["objID", "MJD", ra_col, dec_col]

    if "X_Win" in tab.colnames:
        keep.append("X_Win")
    if "Y_Win" in tab.colnames:
        keep.append("Y_Win")
    if "Flag_ISO_Num" in tab.colnames:
        keep.append("Flag_ISO_Num")

    # keep photometry/quality columns if present (NO filtering here)
    if "FWHM" in tab.colnames:
        keep.append("FWHM")
    if "Mag_PSF" in tab.colnames:
        keep.append("Mag_PSF")
    if "MagErr_PSF" in tab.colnames:
        keep.append("MagErr_PSF")

    tab = tab[keep]
    tab.rename_column(ra_col, "RA")
    tab.rename_column(dec_col, "DEC")

    # rename optional columns to consistent internal names
    if "Mag_PSF" in tab.colnames:
        tab.rename_column("Mag_PSF", "MAG_PSF")
    if "MagErr_PSF" in tab.colnames:
        tab.rename_column("MagErr_PSF", "MAGERR_PSF")

    m = np.isfinite(tab["RA"]) & np.isfinite(tab["DEC"])
    return tab[m]


def filter_edge_shell_artifacts(tab, edge_shell_min=300.0, edge_shell_max=500.0):
    """
    Remove detections in the known bad shell just inside the catalog edge mask.

    Only drop detections that satisfy both:
      - nearest edge distance in [edge_shell_min, edge_shell_max)
      - Flag_ISO_Num > 0
    """
    need = {"X_Win", "Y_Win", "Flag_ISO_Num"}
    if len(tab) == 0 or not need.issubset(tab.colnames):
        return tab

    x = np.asarray(tab["X_Win"], dtype=float)
    y = np.asarray(tab["Y_Win"], dtype=float)
    flag_iso = np.asarray(tab["Flag_ISO_Num"], dtype=int)

    nearest_edge = np.minimum.reduce([
        x,
        9216.0 - x,
        y,
        9232.0 - y,
    ])
    bad_shell = (
        np.isfinite(nearest_edge)
        & (nearest_edge >= float(edge_shell_min))
        & (nearest_edge < float(edge_shell_max))
        & (flag_iso > 0)
    )
    return tab[~bad_shell]

# ============================================================
# Image center and FoV radius (deg)
# ============================================================

def _header_mid_mjd(hdr):
    try:
        from targeted_observing.unknown_pipeline.exposure_timing import header_mid_mjd
    except ImportError:  # Direct script entry point inside this isolated prototype.
        from targeted_observing.unknown_pipeline.exposure_timing import header_mid_mjd
    return header_mid_mjd(hdr)


def image_center_and_radius(fn):
    with fits.open(fn, memmap=False) as hdul:
        for h in (1, 0):
            if h >= len(hdul):
                continue
            hdr = hdul[h].header
            if "CRVAL1" not in hdr or "CRVAL2" not in hdr:
                continue
            w = WCS(hdr).celestial
            nx, ny = 9216, 9232
            if nx is None or ny is None:
                continue

            ra0 = hdr.get("CEN_RA", hdr.get("CRVAL1"))
            dec0 = hdr.get("CEN_DEC", hdr.get("CRVAL2"))
            # Timing often lives in the primary HDU while the WCS is in HDU 1.
            timing_header = hdul[0].header.copy()
            timing_header.update(hdr)
            mid_mjd = _header_mid_mjd(timing_header)
            if mid_mjd is None:
                raise ValueError(f"Missing or invalid exposure timing: {fn}")

            # pixel scale (deg/pix)
            if w.wcs.cd is not None:
                cd = w.wcs.cd
                pixscale = np.sqrt(np.abs(np.linalg.det(cd)))
            else:
                pixscale = np.mean(np.abs(w.wcs.cdelt))

            fov_r = 0.5 * np.sqrt(nx**2 + ny**2) * pixscale
            return float(ra0), float(dec0), float(fov_r), mid_mjd

    return None, None, None, None


# ============================================================
# Group exposures by rough overlap (center distance < r1+r2)
# ============================================================

def group_exposures(cat_files, max_sep_deg=0.5):
    """
    Group exposures by image-center separation < max_sep_deg (deg).
    This prevents chain-merging across neighboring fields.
    """
    exps = []
    for fn in cat_files:
        ra, dec, r, mid_mjd = image_center_and_radius(fn)
        if ra is None:
            continue
        exps.append((fn, ra, dec, r, mid_mjd))

    exps.sort(key=lambda x: (x[4] is None, np.inf if x[4] is None else x[4], x[0]))
    groups = []

    for fn, ra, dec, r, mid_mjd in exps:
        c = SkyCoord(ra, dec, unit="deg")
        placed = False

        for g in groups:
            # use the FIRST exposure center as the group's anchor (prevents chain merge)
            _, ra0, dec0, _, _ = g[0]
            c0 = SkyCoord(ra0, dec0, unit="deg")
            if c.separation(c0).deg < max_sep_deg:
                g.append((fn, ra, dec, r, mid_mjd))
                placed = True
                break

        if not placed:
            groups.append([(fn, ra, dec, r, mid_mjd)])

    return groups


# ============================================================
# Common coverage mask via reproject, with linear WCS
# ============================================================

def common_mask_from_group_reproject(files, hdu_index=1, erode_pix=0):
    """
    Returns (ref_wcs_lin, common_mask_bool) using reproject with linearized WCS.
    May raise exceptions if headers are badly broken (caller should catch).
    """
    if not _HAS_REPROJECT:
        raise RuntimeError("reproject is not available")

    ref_fn = files[0]
    with fits.open(ref_fn, memmap=False) as hdul:
        ref_hdr0 = hdul[hdu_index].header
        shape_out = (9232, 9216)
        ref_hdr = linearize_wcs_header(ref_hdr0)
        ref_wcs = WCS(ref_hdr).celestial

    masks = []
    for fn in files:
        with fits.open(fn, memmap=False) as hdul:
            hdr0 = hdul[hdu_index].header
            hdr = linearize_wcs_header(hdr0)
            wcs = WCS(hdr).celestial
            img = np.ones((9232, 9216), dtype=np.float32)

        # order=0 nearest neighbor
        try:
            _, footprint = reproject_interp(
                (img, wcs),
                ref_wcs,
                shape_out=shape_out,
                order=0,
                return_footprint=True
            )
        except TypeError:
            _, footprint = reproject_interp(
                (img, wcs),
                ref_wcs,
                shape_out=shape_out,
                order=0
            )

        masks.append(footprint > 0)

    common = np.logical_and.reduce(masks)

    # Optional conservative erosion to absorb edge errors from linearization
    if erode_pix and erode_pix > 0 and _HAS_SCIPY:
        st = generate_binary_structure(2, 2)      # 3x3 with diagonals
        st = iterate_structure(st, int(erode_pix)) # grow structuring element
        common = binary_erosion(common, structure=st)
    else:
        # No scipy: do nothing (still works)
        pass

    return ref_wcs, common


def apply_mask(tab, wcs, mask):
    """Keep sources whose sky position falls inside mask in ref_wcs pixel grid."""
    if len(tab) == 0:
        return tab

    sky = SkyCoord(tab["RA"], tab["DEC"], unit="deg")
    x, y = wcs.world_to_pixel(sky)
    x = x.astype(np.int64)
    y = y.astype(np.int64)

    ok = (
        (x >= 0) & (x < mask.shape[1]) &
        (y >= 0) & (y < mask.shape[0])
    )
    idx = np.where(ok)[0]
    keep = np.zeros(len(tab), dtype=bool)
    keep[idx] = mask[y[idx], x[idx]]
    return tab[keep]


# ============================================================
# Fallback common-sky cut (spherical incircle of FoVs)
# ============================================================

def mask_common_sky_incircle(tab, centers, radii, margin_deg=0.1):
    """Fallback: keep sources inside all FoVs (minus margin) in spherical space."""
    if len(tab) == 0:
        return tab

    c_src = SkyCoord(tab["RA"], tab["DEC"], unit="deg")
    keep = np.ones(len(tab), dtype=bool)
    for (ra0, dec0), R in zip(centers, radii):
        c0 = SkyCoord(ra0, dec0, unit="deg")
        keep &= (c_src.separation(c0).deg < (R - margin_deg))
    return tab[keep]


# ============================================================
# Static source removal (robust to empty catalogs)
# ============================================================

def remove_static_sources(tabs, r_arcsec=0.5, min_repeat=2):
    """
    Remove static sources repeating in >=min_repeat exposures within r_arcsec.
    Robust to empty catalogs. Uses bincount to accumulate match counts onto reference catalog.
    """
    if tabs is None or len(tabs) == 0:
        return tabs

    lens = np.array([len(t) for t in tabs], dtype=int)
    if np.all(lens == 0):
        return tabs

    # choose largest non-empty catalog as reference
    ref_idx = int(np.argmax(lens))
    ref = tabs[ref_idx]
    if len(ref) == 0:
        return tabs

    cref = SkyCoord(ref["RA"], ref["DEC"], unit="deg")
    nref = len(ref)

    # counts per ref source: start at 1 to count the reference exposure itself
    counts = np.ones(nref, dtype=int)

    # accumulate matches from other exposures onto reference indices
    for i, tab in enumerate(tabs):
        if i == ref_idx or len(tab) == 0:
            continue

        c = SkyCoord(tab["RA"], tab["DEC"], unit="deg")
        idx, sep, _ = c.match_to_catalog_sky(cref)

        hit = (sep.arcsec < r_arcsec)
        if np.any(hit):
            # add 1 to the matched reference entries
            counts += np.bincount(idx[hit], minlength=nref)

    static_ref = (counts >= int(min_repeat))

    # remove static sources from each tab by matching to reference and masking
    out = []
    for tab in tabs:
        if len(tab) == 0:
            out.append(tab)
            continue

        c = SkyCoord(tab["RA"], tab["DEC"], unit="deg")
        idx, sep, _ = c.match_to_catalog_sky(cref)
        is_static = (sep.arcsec < r_arcsec) & static_ref[idx]
        out.append(tab[~is_static])

    return out


# ============================================================
# Two-point tracklets (spherical)
# ============================================================

def pair_two_exposures(tab1, tab2, vmin, vmax, dmag_max=1.0, file1=None, file2=None, mjd1=None, mjd2=None):
    if len(tab1) == 0 or len(tab2) == 0:
        return None

    c1 = SkyCoord(tab1["RA"], tab1["DEC"], unit="deg")
    c2 = SkyCoord(tab2["RA"], tab2["DEC"], unit="deg")

    if mjd1 is None:
        mjd1 = float(np.median(tab1["MJD"]))
    if mjd2 is None:
        mjd2 = float(np.median(tab2["MJD"]))
    dt_hr = (mjd2 - mjd1) * 24.0
    if not np.isfinite(dt_hr) or dt_hr <= 0:
        return None

    sep_min = float(vmin) * dt_hr
    sep_max = float(vmax) * dt_hr
    if not np.isfinite(sep_max) or sep_max <= 0:
        return None

    idx1, idx2, sep, _ = c1.search_around_sky(c2, seplimit=sep_max * u.arcsec)
    if len(idx1) == 0:
        return None

    v = sep.arcsec / dt_hr  # arcsec / hour
    ok = (sep.arcsec >= sep_min) & (v <= vmax)

    # photometry (optional)
    has_mag = ("MAG_PSF" in tab1.colnames) and ("MAG_PSF" in tab2.colnames)
    if has_mag:
        m1 = np.array(tab1["MAG_PSF"], dtype=float)
        m2 = np.array(tab2["MAG_PSF"], dtype=float)
        dmag = m2[idx1] - m1[idx2]
        if dmag_max is not None:
            ok &= np.isfinite(dmag) & (np.abs(dmag) <= float(dmag_max))
    else:
        dmag = None  # do not output column if not available

    sel = np.where(ok)[0]
    if sel.size == 0:
        return None

    # optional per-detection columns
    has_fwhm = ("FWHM" in tab1.colnames) and ("FWHM" in tab2.colnames)
    has_merr = ("MAGERR_PSF" in tab1.colnames) and ("MAGERR_PSF" in tab2.colnames)

    # normalize file paths (absolute)
    file1 = os.path.abspath(file1) if file1 is not None else ""
    file2 = os.path.abspath(file2) if file2 is not None else ""

    rows = []
    for i in sel:
        j = int(idx1[i])
        k = int(idx2[i])
        row = [
            float(tab1["RA"][k]), float(tab1["DEC"][k]),
            float(tab2["RA"][j]), float(tab2["DEC"][j]),
            float(v[i]),
            int(tab1["objID"][k]), int(tab2["objID"][j]),
            mjd1, mjd2,
            file1, file2
        ]

        if has_fwhm:
            row += [float(tab1["FWHM"][k]), float(tab2["FWHM"][j])]
        if has_mag:
            row += [float(tab1["MAG_PSF"][k]), float(tab2["MAG_PSF"][j])]
        if has_merr:
            row += [float(tab1["MAGERR_PSF"][k]), float(tab2["MAGERR_PSF"][j])]
        if dmag is not None:
            row += [float(dmag[i])]

        rows.append(tuple(row))

    names = [
        "ra1", "dec1", "ra2", "dec2",
        "v_arcsec_hr",
        "objID1", "objID2",
        "mjd1", "mjd2",
        "file1", "file2"
    ]

    if has_fwhm:
        names += ["fwhm1", "fwhm2"]
    if has_mag:
        names += ["mag_psf1", "mag_psf2"]
    if has_merr:
        names += ["magerr_psf1", "magerr_psf2"]
    if dmag is not None:
        names += ["dmag"]

    t = Table(rows=rows, names=names)

    # force fixed-width unicode columns for FITS safety
    t["file1"] = np.array(t["file1"], dtype="U512")
    t["file2"] = np.array(t["file2"], dtype="U512")

    return t

def filter_tracklets_near_mask_edge(
    trk,
    wcs_ref,
    common_mask,
    edge_pix=50
):
    """
    Remove tracklets whose any endpoint lies outside the
    eroded common mask (i.e. within edge_pix of the mask boundary).
    """
    if len(trk) == 0:
        return trk

    # 1) Erode the common mask to define a safe interior region
    safe_mask = binary_erosion(common_mask, iterations=edge_pix)

    ny, nx = safe_mask.shape

    # 2) Project tracklet endpoints to ref pixel coordinates
    c1 = SkyCoord(trk["ra1"], trk["dec1"], unit="deg")
    c2 = SkyCoord(trk["ra2"], trk["dec2"], unit="deg")

    x1, y1 = wcs_ref.world_to_pixel(c1)
    x2, y2 = wcs_ref.world_to_pixel(c2)

    x1 = np.asarray(x1, dtype=int)
    y1 = np.asarray(y1, dtype=int)
    x2 = np.asarray(x2, dtype=int)
    y2 = np.asarray(y2, dtype=int)

    # 3) Check inside bounds
    def inside(x, y):
        return (x >= 0) & (x < nx) & (y >= 0) & (y < ny)

    ok1 = inside(x1, y1)
    ok2 = inside(x2, y2)

    keep = ok1 & ok2
    keep &= safe_mask[y1, x1]
    keep &= safe_mask[y2, x2]

    return trk[keep]

# ============================================================
# Main
# ============================================================

def exposure_pairs(filenames, mid_mjds, non_mp_min_gap_minutes, non_mp_max_gap_minutes=None,
                   non_mp_pairing="sequence"):
    if not non_mp_min_gap_minutes:
        return [(i, i + 1) for i in range(len(filenames) - 1)]

    is_mp = [Path(fn).name.startswith("OBJ_MP_") for fn in filenames]
    pairs = [(i, i + 1) for i in range(len(filenames) - 1) if is_mp[i] and is_mp[i + 1]]
    if non_mp_pairing == "rolling":
        non_mp = [i for i, mp in enumerate(is_mp) if not mp]
        epochs = [mid_mjds[i] for i in non_mp]
        for offset, i in enumerate(non_mp):
            deadline = math.nextafter(mid_mjds[i] + non_mp_min_gap_minutes / 1440, math.inf)
            j = bisect_right(epochs, deadline, lo=offset + 1)
            if j == len(non_mp):
                continue
            if non_mp_max_gap_minutes is not None:
                latest = math.nextafter(mid_mjds[i] + non_mp_max_gap_minutes / 1440, math.inf)
                if epochs[j] > latest:
                    continue
            pairs.append((i, non_mp[j]))
        return sorted(pairs)
    if non_mp_pairing != "sequence":
        raise ValueError(f"Unknown non-MP pairing mode: {non_mp_pairing}")
    last = None
    deadline = -math.inf
    latest = math.inf
    for i, mp in enumerate(is_mp):
        if mp or mid_mjds[i] <= deadline:
            continue
        if last is not None and mid_mjds[i] <= latest:
            pairs.append((last, i))
        # Start at this exposure even when the preceding segment ended.
        last = i
        # The strict cutoff also excludes a timestamp one float ULP above it.
        deadline = math.nextafter(mid_mjds[i] + non_mp_min_gap_minutes / 1440, math.inf)
        if non_mp_max_gap_minutes is not None:
            latest = math.nextafter(mid_mjds[i] + non_mp_max_gap_minutes / 1440, math.inf)
    return sorted(pairs)


def process_one_group(payload):
    """
    Top-level worker for ProcessPoolExecutor (must be picklable).
    No prints. Returns dict with log string.
    """
    import traceback

    gi, g, ad, outdir = payload
    log_lines = []

    def log(s):
        log_lines.append(s)

    try:
        if len(g) < 2:
            log(f"[group {gi:03d}] skip: len(g)<2")
            return {"gi": gi, "status": "skip_len<2", "ntrk": 0, "log": "\n".join(log_lines)}

        log(f"[group {gi:03d}] start n_exp={len(g)}")

        fns = [x[0] for x in g]
        centers = [(x[1], x[2]) for x in g]
        radii = [x[3] for x in g]
        mid_mjds = [x[4] for x in g]

        # --- read catalogs first ---
        raw_tabs = [read_l2_catalog(fn) for fn in fns]

        used_fallback = False
        wcs_ref = None
        common = None
        if ad["skip_common_area"]:
            tabs = raw_tabs
            log(f"[group {gi:03d}] common_area=skipped")
        else:
            try:
                wcs_ref, common = common_mask_from_group_reproject(
                    fns, hdu_index=ad["hdu"], erode_pix=ad["erode_pix"]
                )
                tabs = [apply_mask(tab, wcs_ref, common) for tab in raw_tabs]
                log(f"[group {gi:03d}] common_area=reproject-lin erode_pix={ad['erode_pix']}")
                log(f"[group {gi:03d}] common_mask True fraction={float(np.mean(common)):.6f}")
            except Exception as e:
                used_fallback = True
                tabs = [mask_common_sky_incircle(tab, centers, radii, margin_deg=ad["fallback_margin"])
                        for tab in raw_tabs]
                log(f"[group {gi:03d}] common_area=fallback margin_deg={ad['fallback_margin']:.3f}  err={repr(e)}")

        raw_ns = [len(t) for t in raw_tabs]
        cut_ns = [len(t) for t in tabs]
        common_mode = "skipped" if ad["skip_common_area"] else ("fallback" if used_fallback else "reproj-lin")
        log(f"[group {gi:03d}] raw Ns={raw_ns}")
        log(f"[group {gi:03d}] after common-area Ns={cut_ns} ({common_mode})")

        if sum(len(t) > 0 for t in tabs) < 2:
            log(f"[group {gi:03d}] skip: fewer than 2 exposures with sources after common-area cut")
            return {"gi": gi, "status": "skip_after_common", "ntrk": 0,
                    "used_fallback": used_fallback, "log": "\n".join(log_lines)}

        # --- remove edge-shell artifacts before static-source removal ---
        pre_edge_ns = [len(t) for t in tabs]
        tabs = [
            filter_edge_shell_artifacts(
                tab,
                edge_shell_min=ad["edge_shell_min"],
                edge_shell_max=ad["edge_shell_max"],
            )
            for tab in tabs
        ]
        post_edge_ns = [len(t) for t in tabs]
        log(f"[group {gi:03d}] after edge-shell filter: {post_edge_ns} "
            f"(edge_shell_min={ad['edge_shell_min']}, edge_shell_max={ad['edge_shell_max']}, "
            f"removed={sum(pre - post for pre, post in zip(pre_edge_ns, post_edge_ns))})")

        # --- remove static sources ---
        tabs = remove_static_sources(tabs, r_arcsec=ad["r_static"], min_repeat=ad["min_repeat"])
        log(f"[group {gi:03d}] after static removal: " +
            ", ".join([f"exp{i}={len(tabs[i])}" for i in range(len(tabs))]))

        if sum(len(t) > 0 for t in tabs) < 2:
            log(f"[group {gi:03d}] skip: fewer than 2 exposures with sources after static removal")
            return {"gi": gi, "status": "skip_after_static", "ntrk": 0,
                    "used_fallback": used_fallback, "log": "\n".join(log_lines)}

        # --- build two-point tracklets from eligible exposure pairs ---
        all_trk = []
        n_candidate_tracklets = 0
        pairs = exposure_pairs(fns, mid_mjds, ad["non_mp_min_gap_minutes"], ad["non_mp_max_gap_minutes"],
                               ad["non_mp_pairing"])
        log(f"[group {gi:03d}] eligible exposure pairs={len(pairs)}")
        for i, j in pairs:
            t = pair_two_exposures(
                    tabs[i], tabs[j],
                    ad["vmin"], ad["vmax"],
                    dmag_max=ad["dmag_max"],
                    file1=fns[i],
                    file2=fns[j],
                    mjd1=mid_mjds[i],
                    mjd2=mid_mjds[j],
                )
            if t is not None:
                t["group"] = gi
                t["exp_i"] = i
                t["exp_j"] = j
                all_trk.append(t)
                n_candidate_tracklets += len(t)
                if ad["max_tracklets_per_group"] > 0 and n_candidate_tracklets > ad["max_tracklets_per_group"]:
                    log(
                        f"[group {gi:03d}] skip: candidate tracklets {n_candidate_tracklets} "
                        f"exceeds max_tracklets_per_group={ad['max_tracklets_per_group']}"
                    )
                    return {
                        "gi": gi,
                        "status": "skip_too_many_tracklets",
                        "ntrk": 0,
                        "candidate_ntrk": int(n_candidate_tracklets),
                        "used_fallback": used_fallback,
                        "log": "\n".join(log_lines),
                    }

        if not all_trk:
            log(f"[group {gi:03d}] skip: no tracklets")
            return {"gi": gi, "status": "no_tracklets", "ntrk": 0,
                    "used_fallback": used_fallback, "log": "\n".join(log_lines)}

        trk = vstack(all_trk)

        # edge filter ONLY when reproject succeeded (we have wcs_ref/common)
        if (not used_fallback) and (wcs_ref is not None) and (common is not None) and ad["edge_pix"] > 0:
            n0 = len(trk)
            trk = filter_tracklets_near_mask_edge(trk, wcs_ref, common, edge_pix=ad["edge_pix"])
            log(f"[group {gi:03d}] edge_veto_pix={ad['edge_pix']} : {n0} -> {len(trk)}")
        else:
            log(f"[group {gi:03d}] edge_veto skipped ({'fallback' if used_fallback else 'no_mask'})")

        if len(trk) == 0:
            log(f"[group {gi:03d}] skip: all tracklets filtered")
            return {"gi": gi, "status": "all_filtered", "ntrk": 0,
                    "used_fallback": used_fallback, "log": "\n".join(log_lines)}

        if ad["max_tracklets_per_group"] > 0 and len(trk) > ad["max_tracklets_per_group"]:
            log(
                f"[group {gi:03d}] skip: tracklets {len(trk)} exceeds "
                f"max_tracklets_per_group={ad['max_tracklets_per_group']}"
            )
            return {
                "gi": gi,
                "status": "skip_too_many_tracklets",
                "ntrk": 0,
                "candidate_ntrk": int(len(trk)),
                "used_fallback": used_fallback,
                "log": "\n".join(log_lines),
            }

        # tracklet_id: yyyymmdd + group(4) + exp_i(2) + exp_j(2) + seq(4), seq within group
        group_id = gi + 1
        exp_i = np.array(trk["exp_i"], dtype=int)
        exp_j = np.array(trk["exp_j"], dtype=int)
        seq = np.arange(1, len(trk) + 1, dtype=int)
        tids = [
            f"{ad['night']}{group_id:04d}{i:02d}{j:02d}{s:04d}"
            for i, j, s in zip(exp_i, exp_j, seq)
        ]
        trk["tracklet_id"] = np.array(tids, dtype="U32")

        out = os.path.join(outdir, f"tracklets_{ad['night']}_g{gi:03d}.fits")
        trk.meta["used_fallback_common_area"] = bool(used_fallback)
        trk.meta["erode_pix"] = int(ad["erode_pix"])
        trk.meta["r_static_arcsec"] = float(ad["r_static"])
        trk.meta["vmin_arcsec_hr"] = float(ad["vmin"])
        trk.meta["vmax_arcsec_hr"] = float(ad["vmax"])
        trk.meta["edge_pix"] = int(ad["edge_pix"])
        trk.meta["skip_common_area"] = bool(ad["skip_common_area"])
        trk.meta["edge_shell_min"] = float(ad["edge_shell_min"])
        trk.meta["edge_shell_max"] = float(ad["edge_shell_max"])
        trk.write(out, overwrite=True)

        ra_med = float(np.median(trk["ra1"]))
        dec_med = float(np.median(trk["dec1"]))
        log(f"[group {gi:03d}] DONE tracklets={len(trk)} med(RA,Dec)=({ra_med:.3f},{dec_med:.3f}) -> {out}")

        return {"gi": gi, "status": "ok", "ntrk": int(len(trk)),
                "used_fallback": used_fallback, "out": out,
                "log": "\n".join(log_lines)}

    except Exception as e:
        log(f"[group {gi:03d}] ERROR: {repr(e)}")
        log(traceback.format_exc())
        return {"gi": gi, "status": "error", "ntrk": 0, "log": "\n".join(log_lines)}


def main():
    from concurrent.futures import ProcessPoolExecutor, as_completed

    ap = argparse.ArgumentParser()
    ap.add_argument("night", help="e.g. 20251206")
    ap.add_argument("--root", required=True, help="Explicit local test data root")
    ap.add_argument("--input-subdir", default="mask_gaia",
                    help="input subdirectory under <root>/<night>/ that contains Gaia-masked L2 catalogs")
    ap.add_argument("--outdir", required=True, help="Explicit local test output directory")
    ap.add_argument("--mag-max", type=float, default=None)

    ap.add_argument("--vmin", type=float, default=3.0)
    ap.add_argument("--vmax", type=float, default=63.0)
    ap.add_argument("--dmag-max", type=float, default=1.0)
    ap.add_argument("--non-mp-min-gap-minutes", type=float, default=0.0,
                    help="select successive non-MP frames beyond this gap within each pointing group")
    ap.add_argument("--non-mp-max-gap-minutes", type=float,
                    help="exclude non-MP exposure pairs beyond this gap within each pointing group")
    ap.add_argument("--non-mp-pairing", choices=("sequence", "rolling"), default="sequence",
                    help="use one spaced sequence, or start at every non-MP exposure")

    ap.add_argument("--r-static", type=float, default=2.0, help="arcsec")
    ap.add_argument("--min-repeat", type=int, default=2)

    ap.add_argument("--erode-pix", type=int, default=30,
                    help="Erode common mask by N pixels (0 disables). Requires scipy for effect.")
    ap.add_argument("--fallback-margin", type=float, default=0.1,
                    help="deg, only used in spherical fallback common-area cut")

    ap.add_argument("--hdu", type=int, default=1)

    # NEW: parallel + logging
    ap.add_argument("--nproc", type=int, default=6, help="number of processes for groups")
    ap.add_argument("--edge-pix", type=int, default=500, help="tracklet edge veto in pixels (reproject only)")
    ap.add_argument("--log", default=None, help="log file path (default: outdir/make_tracklet.log)")
    ap.add_argument("--skip-common-area", action=argparse.BooleanOptionalAction, default=True,
                    help="skip common-area masking after exposure grouping (default: enabled)")
    ap.add_argument("--edge-shell-min", type=float, default=300.0,
                    help="lower bound of the bad-shell edge distance filter in pixels")
    ap.add_argument("--edge-shell-max", type=float, default=500.0,
                    help="upper bound of the bad-shell edge distance filter in pixels")
    ap.add_argument("--max-tracklets-per-group", type=int, default=100000,
                    help="skip one exposure group if it would produce more than this many tracklets; <=0 disables")

    ap.add_argument("--science-manifest", required=True, help="Validated common night input JSON")
    args = ap.parse_args()
    if not math.isfinite(args.non_mp_min_gap_minutes) or args.non_mp_min_gap_minutes < 0:
        ap.error("--non-mp-min-gap-minutes must be finite and nonnegative")
    if args.non_mp_max_gap_minutes is not None and (
        not math.isfinite(args.non_mp_max_gap_minutes)
        or not 0 < args.non_mp_min_gap_minutes < args.non_mp_max_gap_minutes
    ):
        ap.error("--non-mp-max-gap-minutes requires a positive minimum gap and must be finite and larger")

    l2 = os.path.join(args.root, args.night, args.input_subdir)
    from targeted_observing.science_manifest import load
    manifest = load(args.science_manifest)
    if manifest["night"] != args.night:
        raise ValueError("Manifest night mismatch")
    files = [os.path.join(l2, row["file"]) for row in manifest["accepted"]
             if os.path.isfile(os.path.join(l2, row["file"]))]

    if args.outdir is None:
        outdir = os.path.join(args.root, args.night, "tracklets_linreproj")
    else:
        outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)

    log_fn = args.log if args.log is not None else os.path.join(outdir, "make_tracklet.log")

    groups = group_exposures(files, max_sep_deg=0.5)

    # pack args into plain dict (safe to pickle)
    ad = dict(
        night=args.night,
        vmin=float(args.vmin),
        vmax=float(args.vmax),
        dmag_max=float(args.dmag_max),
        non_mp_min_gap_minutes=args.non_mp_min_gap_minutes,
        non_mp_max_gap_minutes=args.non_mp_max_gap_minutes,
        non_mp_pairing=args.non_mp_pairing,
        r_static=float(args.r_static),
        min_repeat=int(args.min_repeat),
        erode_pix=int(args.erode_pix),
        fallback_margin=float(args.fallback_margin),
        hdu=int(args.hdu),
        edge_pix=int(args.edge_pix),
        skip_common_area=bool(args.skip_common_area),
        edge_shell_min=float(args.edge_shell_min),
        edge_shell_max=float(args.edge_shell_max),
        max_tracklets_per_group=int(args.max_tracklets_per_group),
    )

    tasks = [(gi, g, ad, outdir) for gi, g in enumerate(groups) if len(g) >= 2]

    # run in parallel and log in main process
    results = {}
    with ProcessPoolExecutor(max_workers=args.nproc) as ex:
        futs = {ex.submit(process_one_group, t): t[0] for t in tasks}
        for fut in as_completed(futs):
            res = fut.result()
            results[res["gi"]] = res

    # write log in group index order for readability
    with open(log_fn, "w", encoding="utf-8") as f:
        f.write(f"night={args.night} nproc={args.nproc} n_groups={len(tasks)}\n")
        f.write(f"outdir={outdir}\n")
        f.write(f"params: vmin={args.vmin} vmax={args.vmax} "
                f"non_mp_min_gap_minutes={args.non_mp_min_gap_minutes} "
                f"non_mp_pairing={args.non_mp_pairing} "
                f"non_mp_max_gap_minutes={args.non_mp_max_gap_minutes} r_static={args.r_static} "
                f"min_repeat={args.min_repeat} erode_pix={args.erode_pix} "
                f"edge_pix={args.edge_pix} fallback_margin={args.fallback_margin} "
                f"hdu={args.hdu} skip_common_area={args.skip_common_area} "
                f"edge_shell_min={args.edge_shell_min} edge_shell_max={args.edge_shell_max} "
                f"max_tracklets_per_group={args.max_tracklets_per_group}\n")
        f.write("=" * 80 + "\n")

        for gi in sorted(results.keys()):
            f.write(results[gi].get("log", "") + "\n")
            f.write("-" * 80 + "\n")


if __name__ == "__main__":
    main()
