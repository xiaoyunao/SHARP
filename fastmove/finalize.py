"""Write and validate the year catalog, night coverage, and cutout cross-references."""
from __future__ import annotations

import argparse
from collections import Counter
import json
import os
from pathlib import Path

from astropy.io import fits
from astropy.table import MaskedColumn, Table
import numpy as np
from PIL import Image

from inventory import AUXILIARY, END, START, nights_between, save_json
from trail import (DISPLAY_VMAX_SIGMA, DISPLAY_VMIN_SIGMA, PNG_SIZE, asteroid_identification,
                   cutout_labels, render)


GROUPS = {"orbit":"ORBIT_", "ephemeris":"EPH_", "exposure":"HDR_", "fit_fit":"FIT_", "l2_row":"L2_"}
ANNOTATION = {
    "EPH_TRAIL_LENGTH_PIX": ("pix", "Sum of WCS-projected centerline segments"),
    "EPH_TRAIL_LENGTH_ARCSEC": ("arcsec", "Sum of great-circle segment lengths"),
    "EPH_SPEED_ARCSEC_S": ("arcsec/s", "Centerline length divided by measured shutter-open duration"),
    "EPH_SPEED_MID_ARCSEC_S": ("arcsec/s", "Magnitude of Horizons inertial mid-exposure angular velocity"),
    "EPH_ANGULAR_SPEED_THRESHOLD_ARCSEC_S": ("arcsec/s", "Two FWHM divided by exposure at local along-trail scale"),
    "EPH_PIXEL_SCALE_ARCSEC": ("arcsec/pix", "Local area scale from the full TPV WCS"),
    "EPH_PIXEL_SCALE_ALONG_ARCSEC": ("arcsec/pix", "Effective scale along the projected exposure track"),
    "EPH_MAX_SMAA_OVER_EXPOSURE_ARCSEC": ("arcsec", "Largest Horizons formal 3-sigma semimajor axis across the exposure"),
    "EPH_VMAG": ("mag", "Horizons integrated apparent Johnson V forecast, phase included"),
    "HDR_SKYMAG": ("mag / arcsec2", "Upstream sky surface brightness"),
    "HDR_FWHM_PIX": ("pix", "Image header stellar FWHM in pixel units"),
    "HDR_SEEING_ARCSEC": ("arcsec", "Image header FWHM converted by the header scale"),
    "HDR_EXPTIME": ("s", "Shutter-open duration from exposure timestamps"),
    "FIT_FLUX_ADU": ("adu", "Integrated L1 flux measured against the trailed template"),
    "FIT_FLUX_ERROR_ADU": ("adu", "Background and source shot-noise uncertainty"),
    "FIT_MAG": ("mag", "Forced integrated trail magnitude from the frame CCDZP"),
    "FIT_MAG_ERROR": ("mag", "Statistical measurement error, excluding frame zero-point error"),
    "FIT_STAR_LIMITING_MAG_5SIGMA": ("mag", "Local point-source 5-sigma depth from the same noise"),
    "FIT_TRAIL_LIMITING_MAG_5SIGMA": ("mag", "Local trail 5-sigma limit for the predicted path"),
    "FIT_TRAIL_LIMITING_MAG_USED": ("mag", "Local depth at the actual S/N cut for this search"),
    "ORBIT_EPOCH_TDB": ("d", "Horizons osculating elements epoch in JD TDB"),
    "L2_FWHM": ("deg", "Original upstream catalog FWHM"),
    "MPC_NUMBER": (None, "Permanent Minor Planet Center number; null for unnumbered asteroids"),
    "ASTEROID_NAME": (None, "Official assigned asteroid name, when available"),
    "MPC_DESIGNATION": (None, "Unpacked primary provisional designation for this object"),
}


def flatten(row, identity):
    main = {k.upper():v for k,v in row.items() if k not in {*GROUPS,"l2_associations"}}
    main.update({k.upper():v for k,v in identity.items()})
    for group,prefix in GROUPS.items():
        main.update({prefix+n.upper():v for n,v in row[group].items()})
    return main


def fit_table(rows, minimum=()):
    names = dict.fromkeys(minimum)
    for row in rows:
        names.update(dict.fromkeys(row))
    tab = Table()
    for name in names:
        raw = [row.get(name) for row in rows]
        keep = [v for v in raw if v is not None]
        missing = [v is None for v in raw]
        if keep and all(isinstance(v, bool) for v in keep):
            column = MaskedColumn([0 if v is None else int(v) for v in raw], dtype="i2", mask=missing)
        elif name=="MPC_NUMBER" or (keep and all(isinstance(v, int) for v in keep)):
            column = MaskedColumn([0 if v is None else v for v in raw], dtype="i8", mask=missing)
        elif keep and all(isinstance(v, (int,float)) for v in keep):
            column = MaskedColumn([np.nan if v is None else v for v in raw], dtype="f8", mask=missing)
        else:
            values = ["" if v is None else json.dumps(v, separators=(",",":")) if isinstance(v,(list,dict))
                      else str(v) for v in raw]
            values = [v.encode("ascii", "backslashreplace").decode("ascii") for v in values]
            column = MaskedColumn(values, dtype=f"U{max([1, *map(len, values)])}", mask=missing)
        if name in ANNOTATION:
            column.unit, column.description = ANNOTATION[name]
        tab[name] = column
    return tab


def coverage(meta, report):
    frames = meta["frames"]
    meta_errors = [error for error in meta["errors"] if not AUXILIARY.search(error[0])]
    l1_only = [name for name in meta["l1_without_l2"] if not AUXILIARY.search(name)]
    l2_only = [name for name in meta["l2_without_l1"] if not AUXILIARY.search(name)]
    audit = report.get("audit", [])
    raw_missing = [key for key in meta["raw_without_l1"] if not key.startswith("OBJ_test_")]
    test_only = sum(key.startswith("OBJ_test_") for key in meta["raw_without_l1"])
    result = dict(NIGHT=meta["night"], STATUS=meta["status"], RAW=meta["n_raw"]-test_only, TEST_EXPOSURES=test_only,
                  L1_ELIGIBLE=len(frames), L1_L2_PAIRED=sum(bool(frame["l2"]) for frame in frames),
                  L1_ONLY=len(l1_only), L2_WITHOUT_L1=len(l2_only),
                  RAW_WITHOUT_L1=len(raw_missing), HEADER_ERRORS=len(meta_errors),
                  UNSOLVED_WCS=len(meta["excluded"]), EPHEMERIS_CANDIDATES=len(audit),
                  TRAIL_CANDIDATES=len(report.get("accepted", [])))
    result.update({key.upper():n for key,n in report.get("counts",{}).items()})
    return result, meta_errors


def validate_cutout(out, row, identity):
    image_path = out / row["cutout_png"]
    science_path = out / row["cutout_fits"]
    assert image_path.parent.name == science_path.parent.name == row["night"]
    assert image_path.stem == science_path.stem == row["candidate_id"]
    with fits.open(science_path, checksum=True) as hdus:
        assert hdus[0].shape == (row["cutout_size_pix"],)*2
        assert hdus[0].verify_checksum() == 1
        assert hdus[0].verify_datasum() == 1
        pixels = hdus[0].data
        if np.count_nonzero(np.isfinite(pixels)) < 300:
            raise AssertionError(f"invalid cutout support {science_path}")
        labels = cutout_labels(
            row["object_id"], identity, row["night"], row["ephemeris"]["trail_length_pix"],
            row["fit_fit"]["snr"], row["filename"], row["exposure"]["filter"], row["exposure"]["start_utc"])
        render(pixels, row["fit_fit"]["sky_noise_adu"], labels, image_path)
    with Image.open(image_path) as image:
        assert image.size == PNG_SIZE
        image.verify()


def complete(inventory, out, first, last, identities=None):
    if identities is None:
        identities = out.parent/"mpc_identifiers.json"
    mpc = json.loads(identities.read_text()) if identities.exists() else {}
    nights = list(nights_between(first,last))
    accepted = []
    l2 = []
    night_summary = []
    data_errors = []
    rejection_summary = Counter()
    exposure_issues = []
    for night in nights:
        meta = json.loads((inventory / f"{night}.json").read_text())
        report_path = out / "nightly" / f"{night}.json"
        if not report_path.exists():
            data_errors.append([night, "missing_night_report"])
            report = {}
        else:
            report = json.loads(report_path.read_text())
        summary, errors = coverage(meta, report)
        exposure_issues.extend(dict(NIGHT=night, EXPOSURE=key, STATUS="metadata_error", MESSAGE=detail)
                               for key,detail in errors)
        exposure_issues.extend(dict(NIGHT=night, EXPOSURE=key, STATUS="raw_only_excluded")
                               for key in meta["raw_without_l1"] if not key.startswith("OBJ_test_"))
        night_summary.append(summary)
        rejection_summary.update(report.get("counts", {}))
        for data in report.get("audit", []):
            if data["status"] in ("analysis_error", "waiting_ephemeris", "orbit_changed_in_exposure"):
                data_errors.append([night, data["key"], data["object_id"], data["status"], data.get("detail")])
        for row in report.get("accepted",[]):
            assert row["night"] == night and row["ephemeris"]["trail_length_over_fwhm"] > 2
            assert row["fit_fit"]["snr"] >= row["fit_fit"]["snr_required"]
            obj = row["object_id"]
            identity = asteroid_identification(obj, row["orbit"].get("horizons_name"), mpc.get(obj))
            validate_cutout(out, row, identity)
            accepted.append(flatten(row, identity))
            for order, match in enumerate(row["l2_associations"], 1):
                ar = {"CANDIDATE_ID":row["candidate_id"], "RANK":order,
                      **{k.upper():v for k,v in match.items() if k!="photometry"}}
                ar.update({f"L2_{k.upper()}":v for k,v in match["photometry"].items()})
                l2.append(ar)

    accepted.sort(key=lambda x:(x["NIGHT"], x["EPH_JD_MID_UTC"], x["OBJECT_ID"]))
    identifiers = {r["CANDIDATE_ID"] for r in accepted}
    assert len(identifiers) == len(accepted)
    tables = [
        ("CANDIDATES", fit_table(accepted, ("CANDIDATE_ID","NIGHT","OBJECT_ID"))),
        ("L2_NEARBY", fit_table(l2, ("CANDIDATE_ID","RANK"))),
        ("NIGHT_COVERAGE", fit_table(night_summary)),
        ("EXPOSURE_ISSUES", fit_table(exposure_issues, ("NIGHT","EXPOSURE","STATUS"))),
    ]
    descriptions = [
        dict(EXTENSION=ext, COLUMN=name, UNIT=str(tab[name].unit or ""),
             DESCRIPTION=tab[name].description or {
                 "ORBIT_":"Current JPL Horizons osculating solution",
                 "HDR_":"Validated science-frame metadata and original FITS quantities",
                 "FIT_":"Pixel-level matched-trail measurement in calibrated L1",
                 "L2_":"Original L2 value, unchanged and absent when unmatched",
                 "EPH_":"Topocentric ICRF exposure path and its derived values",
             }.get(name.split("_")[0]+"_", "Identification, coverage or association information"))
        for ext,tab in tables for name in tab.colnames
    ]
    tables.append(("COLUMNS",fit_table(descriptions)))
    primary = fits.PrimaryHDU()
    primary.header["MPCSITE"] = "327"
    primary.header["WAVE"] = "Optical"
    primary.header["TIMESYS"] = "UTC"
    primary.header["DATEBEG"] = first
    primary.header["DATEEND"] = last
    primary.header["NCAND"] = len(accepted)
    primary.header["NNIGHTS"] = len(nights)
    primary.header["DATEBAS"] = "SMT observing-directory dates"
    primary.header["SCOPE"] = "Known asteroid trails detected in existing Schmidt L1 images"
    primary.header["INVRAW"] = "RAW-only exposures excluded"
    primary.header["MINFWHM"] = 2
    primary.header["MAXSMAA"] = 20
    primary.header["COMPLETE"] = not bool(data_errors)
    primary.header["PNGVMIN"] = (DISPLAY_VMIN_SIGMA, "PNG minimum in local sky sigma")
    primary.header["PNGVMAX"] = (DISPLAY_VMAX_SIGMA, "PNG maximum in local sky sigma")
    primary.header["FITXYORG"] = 0
    primary.header["L2XYORG"] = 1
    output = out / "fastmove_candidates_20251115_20261115.fits"
    tmp = out / "fastmove_candidates.partial.fits"
    hdus = fits.HDUList([primary]+[fits.BinTableHDU(tab,name=ext) for ext,tab in tables])
    hdus.writeto(tmp, overwrite=True,checksum=True)
    with fits.open(tmp,checksum=True) as opened:
        opened.verify("exception")
        assert len(opened["CANDIDATES"].data)==len(identifiers)
        assert len(opened["NIGHT_COVERAGE"].data)==len(nights)
    os.replace(tmp,output)
    summary = dict(complete=not data_errors, nights=len(nights), candidates=len(accepted),
                   objects=len({r["OBJECT_ID"] for r in accepted}),
                   numbered_objects=len({r["MPC_NUMBER"] for r in accepted if r["MPC_NUMBER"] is not None}),
                   mpc_identifier_verified_objects=len({r["OBJECT_ID"] for r in accepted
                                                       if r["DESIGNATION_SOURCE"] == "MPC Identifier"}),
                   exposures_with_trails=len({(r["NIGHT"],r["EXPOSURE_KEY"]) for r in accepted}),
                   nights_with_trails=sum(r["TRAIL_CANDIDATES"]>0 for r in night_summary),
                   usable_l1=sum(r["L1_ELIGIBLE"] for r in night_summary),
                   l1_with_l2=sum(r["L1_L2_PAIRED"] for r in night_summary),
                   raw_without_l1=sum(r["RAW_WITHOUT_L1"] for r in night_summary),
                   empty_nights=sum(r["STATUS"]=="no_science_files" for r in night_summary),
                   raw_only_nights=[r["NIGHT"] for r in night_summary if r["STATUS"]=="unprocessed_science"],
                   image_supported_counts=dict(rejection_summary),
                   l2_status=dict(Counter(r["L2_STATUS"] for r in accepted)), errors=data_errors)
    save_json(out/"coverage_summary.json",summary)
    print(json.dumps(summary,ensure_ascii=False),flush=True)
    return not data_errors


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("inventory", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--start",default=START)
    p.add_argument("--end",default=END)
    p.add_argument("--mpc-identifiers",type=Path)
    a=p.parse_args()
    raise SystemExit(0 if complete(a.inventory,a.out,a.start,a.end,a.mpc_identifiers) else 1)
