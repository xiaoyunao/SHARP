#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from collections import Counter
import json
import shutil
import tarfile
from pathlib import Path
from typing import Any

import numpy as np
from astropy.table import Table
from astropy.io import fits
from targeted_observing.catalog_names import catalog_name, image_name, catalog_path
from targeted_observing.unknown_pipeline.exposure_timing import header_mid_mjd

from export_unknown_ades import build_obs_rows, build_argparser as export_parser, write_psv
from digest2_pipeline import score_snapshot
from unknown_morphology import paths_for, read_current_report, row_hash, digest, atomic_json
from unknown_review_gate import reviewable_rows, ROUTING_VERSION

DETAIL_COLUMNS = [
    ("trk_sub", "U7"),
    ("linkage_id", np.int64),
    ("detection_index", np.int64),
    ("image_name", "U128"),
    ("catalog_name", "U128"),
    ("objID", np.int64),
    ("source_tracklet_ids", "U2048"),
    ("link_tracklet_ids", "U2048"),
    ("groups", "U512"),
    ("exp_pairs", "U512"),
    ("mjd", np.float64),
    ("RA_Win", np.float64),
    ("DEC_Win", np.float64),
    ("RA_PSF", np.float64),
    ("DEC_PSF", np.float64),
    ("RAErr_Win", np.float64),
    ("DECErr_Win", np.float64),
    ("RAErr_PSF", np.float64),
    ("DECErr_PSF", np.float64),
    ("X_Win", np.float64),
    ("Y_Win", np.float64),
    ("Mag_Aper4", np.float64),
    ("MagErr_Aper4", np.float64),
    ("Mag_PSF", np.float64),
    ("MagErr_PSF", np.float64),
    ("Flag", np.int64),
    ("n_obs", np.int64),
    ("n_tracklets", np.int64),
    ("rms_arcsec", np.float64),
    ("med_arcsec", np.float64),
    ("max_arcsec", np.float64),
    ("a_au", np.float64),
    ("ecc", np.float64),
    ("inc_deg", np.float64),
    ("raan_deg", np.float64),
    ("argp_deg", np.float64),
    ("nu_deg", np.float64),
    ("best_v1_kms", np.float64),
    ("lin_rms_arcsec", np.float64),
    ("lin_speed_arcsec_per_day", np.float64),
    ("lin_dir_deg", np.float64),
    ("fallback_ra_deg", np.float64),
    ("fallback_dec_deg", np.float64),
]


def split_semicolon(value: Any) -> list[str]:
    return [item.strip() for item in str(value or "").split(";") if item.strip()]


def load_json_list(path: Path) -> list[dict[str, Any]]:
    rows = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(rows, list):
        raise ValueError(f"Expected JSON list: {path}")
    return rows


def gif_name_for_link(night: str, linkage_id: int) -> str:
    return f"unknown_link_{linkage_id:04d}_{night}.gif"


def safe_trk_sub(row: dict[str, Any]) -> str:
    trk_sub = str(row.get("trk_sub") or row.get("trkSub") or "").strip()
    if trk_sub:
        return trk_sub
    linkage_id = str(row.get("linkage_id", "")).strip()
    return f"link{int(linkage_id):04d}" if linkage_id else "unknown"


def finite_float(value: Any) -> float:
    try:
        if value is np.ma.masked:
            return np.nan
        out = float(value)
    except Exception:
        return np.nan
    return out if np.isfinite(out) else np.nan


def int_value(value: Any, default: int = -1) -> int:
    try:
        if value is np.ma.masked:
            return default
        return int(value)
    except Exception:
        return default


def catalog_name_for_image(image_name: str) -> str:
    return catalog_name(image_name)


def image_name_for_catalog(value: Any) -> str:
    return image_name(value)


def table_from_detail_rows(rows: list[dict[str, Any]]) -> Table:
    names = [name for name, _ in DETAIL_COLUMNS]
    if rows:
        return Table(rows=[{name: row.get(name) for name in names} for row in rows], names=names)
    return Table({name: np.asarray([], dtype=dtype) for name, dtype in DETAIL_COLUMNS})


def load_tracklet_detection_index(night: str, root_out: Path) -> dict[tuple[str, int], dict[str, list[str]]]:
    path = root_out / night / "tracklets_linreproj" / f"tracklets_{night}_ALL.fits"
    if not path.exists():
        return {}
    table = Table.read(path)
    out: dict[tuple[str, int], dict[str, list[str]]] = {}
    for row in table:
        tid = str(row["tracklet_id"]) if "tracklet_id" in table.colnames else ""
        group = str(int_value(row["group"])) if "group" in table.colnames else ""
        exp_pair = ""
        if "exp_i" in table.colnames and "exp_j" in table.colnames:
            exp_pair = f"{int_value(row['exp_i'])}->{int_value(row['exp_j'])}"
        for endpoint in (1, 2):
            file_col = f"file{endpoint}"
            obj_col = f"objID{endpoint}"
            if file_col not in table.colnames or obj_col not in table.colnames:
                continue
            key = (image_name_for_catalog(row[file_col]), int_value(row[obj_col]))
            item = out.setdefault(key, {"tracklet_ids": [], "groups": [], "exp_pairs": []})
            if tid and tid not in item["tracklet_ids"]:
                item["tracklet_ids"].append(tid)
            if group and group not in item["groups"]:
                item["groups"].append(group)
            if exp_pair and exp_pair not in item["exp_pairs"]:
                item["exp_pairs"].append(exp_pair)
    return out


def load_l2_detection(processed_root: Path, night: str, image_name: str, obj_id: int) -> dict[str, Any]:
    path = catalog_path(processed_root,night,image_name)
    if not path.exists():
        return {}
    table = Table.read(path)
    if "objID" not in table.colnames:
        return {}
    matches = table[np.asarray(table["objID"], dtype=np.int64) == int(obj_id)]
    if len(matches) == 0:
        return {}
    row = matches[0]
    result={col: row[col] for col in table.colnames}
    with fits.open(path,memmap=False) as hdus:
        header=hdus[0].header.copy();header.extend(hdus[1].header,update=True)
    mid=header_mid_mjd(header)
    if mid is not None:result['MJD']=mid
    return result


def write_review_detail_fits(
    args: argparse.Namespace,
    rows: list[dict[str, Any]],
    out_dir: Path,
) -> tuple[str, int]:
    night = str(args.night)
    processed_root = Path(args.processed_root)
    root_out = Path(args.root_out)
    tracklet_index = load_tracklet_detection_index(night, root_out)
    fits_path = out_dir / f"{night}_unknown_review_full.fits"
    detail_rows: list[dict[str, Any]] = []

    for row in rows:
        trk_sub = safe_trk_sub(row)
        linkage_id = int_value(row.get("linkage_id"))
        image_names = split_semicolon(row.get("image_names"))
        objids = [int_value(x) for x in split_semicolon(row.get("objids"))]
        fallback_ras = [finite_float(x) for x in split_semicolon(row.get("ras_deg"))]
        fallback_decs = [finite_float(x) for x in split_semicolon(row.get("decs_deg"))]
        link_tracklet_ids = split_semicolon(row.get("tracklet_ids"))

        for idx, image_name in enumerate(image_names):
            obj_id = objids[idx] if idx < len(objids) else -1
            l2 = load_l2_detection(processed_root, night, image_name, obj_id)
            tracklet_item = tracklet_index.get((Path(image_name).name, obj_id), {})
            detail_rows.append(
                {
                    "trk_sub": trk_sub,
                    "linkage_id": linkage_id,
                    "detection_index": idx,
                    "image_name": Path(image_name).name,
                    "catalog_name": catalog_name_for_image(image_name),
                    "objID": obj_id,
                    "source_tracklet_ids": ";".join(tracklet_item.get("tracklet_ids", [])),
                    "link_tracklet_ids": ";".join(link_tracklet_ids),
                    "groups": ";".join(tracklet_item.get("groups", [])),
                    "exp_pairs": ";".join(tracklet_item.get("exp_pairs", [])),
                    "mjd": finite_float(l2.get("MJD", np.nan)),
                    "RA_Win": finite_float(l2.get("RA_Win", np.nan)),
                    "DEC_Win": finite_float(l2.get("DEC_Win", np.nan)),
                    "RA_PSF": finite_float(l2.get("RA_PSF", np.nan)),
                    "DEC_PSF": finite_float(l2.get("DEC_PSF", np.nan)),
                    "RAErr_Win": finite_float(l2.get("RAErr_Win", np.nan)),
                    "DECErr_Win": finite_float(l2.get("DECErr_Win", np.nan)),
                    "RAErr_PSF": finite_float(l2.get("RAErr_PSF", np.nan)),
                    "DECErr_PSF": finite_float(l2.get("DECErr_PSF", np.nan)),
                    "X_Win": finite_float(l2.get("X_Win", l2.get("XWIN_IMAGE", np.nan))),
                    "Y_Win": finite_float(l2.get("Y_Win", l2.get("YWIN_IMAGE", np.nan))),
                    "Mag_Aper4": finite_float(l2.get("Mag_Aper4", np.nan)),
                    "MagErr_Aper4": finite_float(l2.get("MagErr_Aper4", np.nan)),
                    "Mag_PSF": finite_float(l2.get("Mag_PSF", np.nan)),
                    "MagErr_PSF": finite_float(l2.get("MagErr_PSF", np.nan)),
                    "Flag": int_value(l2.get("Flag", -1)),
                    "n_obs": int_value(row.get("n_obs")),
                    "n_tracklets": int_value(row.get("n_tracklets")),
                    "rms_arcsec": finite_float(row.get("rms_arcsec")),
                    "med_arcsec": finite_float(row.get("med_arcsec")),
                    "max_arcsec": finite_float(row.get("max_arcsec")),
                    "a_au": finite_float(row.get("a_au")),
                    "ecc": finite_float(row.get("ecc")),
                    "inc_deg": finite_float(row.get("inc_deg")),
                    "raan_deg": finite_float(row.get("raan_deg")),
                    "argp_deg": finite_float(row.get("argp_deg")),
                    "nu_deg": finite_float(row.get("nu_deg")),
                    "best_v1_kms": finite_float(row.get("best_v1_kms")),
                    "lin_rms_arcsec": finite_float(row.get("lin_rms_arcsec")),
                    "lin_speed_arcsec_per_day": finite_float(row.get("lin_speed_arcsec_per_day")),
                    "lin_dir_deg": finite_float(row.get("lin_dir_deg")),
                    "fallback_ra_deg": fallback_ras[idx] if idx < len(fallback_ras) else np.nan,
                    "fallback_dec_deg": fallback_decs[idx] if idx < len(fallback_decs) else np.nan,
                }
            )

    table_from_detail_rows(detail_rows).write(fits_path, overwrite=True)
    return str(fits_path), len(detail_rows)


def write_review_ades_fits(args: argparse.Namespace, catalog: Path, out_dir: Path) -> tuple[str, int, dict]:
    fits_path = out_dir / f"{args.night}_unknown_review_ades.fits"
    export_args = export_parser().parse_args([str(args.night), "--processed-root", str(args.processed_root),
                                             "--catalog", str(catalog)])
    obs_rows, stats, catalog_rows = build_obs_rows(export_args, return_catalog=True)
    if stats["missing_detection_rows"] or stats["missing_trk_sub_links"]:
        raise ValueError("Incomplete unknown observations; review package blocked")
    report = {"scores": {}}
    if catalog_rows:
        export_args.out = str(out_dir / f"{args.night}_unknown_review_ades.psv")
        write_psv(export_args, obs_rows)
        _, report = score_snapshot(Path(export_args.out), catalog_rows,
                                   Path(args.processed_root) / args.night / "L4" / "digest2")
    (out_dir / "digest2_scores.json").write_text(json.dumps(report, indent=2) + "\n")
    with (out_dir / "digest2_scores.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow(["trkSub", "NEO_NoID", "NEO_Raw", "high_priority", "status"])
        for key, score in sorted(report["scores"].items(), key=lambda kv: -kv[1]["neo_noid"]):
            writer.writerow([key, score["neo_noid"], score["neo_raw"], int(score["neo_noid"] >= 65), score["status"]])
    cols = ["trkSub", "mode", "stn", "obsTime", "ra", "dec", "rmsRA", "rmsDec", "astCat", "mag", "rmsMag", "band", "photCat"]
    if obs_rows:
        Table(rows=[{col: row.get(col, "") for col in cols} for row in obs_rows]).write(fits_path, overwrite=True)
    else:
        Table({col: np.asarray([], dtype="U64") for col in cols}).write(fits_path, overwrite=True)
    return str(fits_path), len(obs_rows), report


def pointing_diagnostics(detail_path, mask_dir, tracklets):
    """Optional audit. A failed check must never suppress a review candidate."""
    try:
        from heliolincrr.pointing_check import annotate, VERSION
        results = annotate(detail_path, mask_dir)
        if results.keys() != set(tracklets):
            raise ValueError("Pointing diagnostics and review IDs disagree")
        return results, {"version": VERSION, "mode": "advisory",
                         "counts": dict(Counter(r["status"] for r in results.values()))}
    except Exception as exc:
        return ({key: {"status": "unavailable"} for key in tracklets},
                {"mode": "advisory", "error": f"{type(exc).__name__}: {exc}"[:320]})


def build_package(args: argparse.Namespace) -> dict[str, Any]:
    night = str(args.night)
    processed_root = Path(args.processed_root)
    plot_root = Path(args.plot_root)
    out_root = Path(args.out_root)
    morphology = read_current_report(night, processed_root)
    source_catalog = Path(args.catalog) if args.catalog else paths_for(night, processed_root)['raw']
    rows, morphology = reviewable_rows(night, processed_root, load_json_list(source_catalog),
                                      strict=bool(args.catalog))
    plot_dir = plot_root / night
    out_dir = Path(args.out_dir) if args.out_dir else out_root / night
    gif_out_dir = out_dir / "gifs"
    out_dir.mkdir(parents=True, exist_ok=True)
    gif_out_dir.mkdir(parents=True, exist_ok=True)

    review_csv = out_dir / f"{night}_unknown_review.csv"
    manifest_json = out_dir / f"{night}_unknown_review_manifest.json"
    previous_decisions = {}
    if review_csv.exists():
        with review_csv.open(newline='') as stream:
            for old in csv.DictReader(stream):
                key = old['tracklet_id']
                if key in previous_decisions:
                    raise ValueError(f'Duplicate prior review decision: {key}')
                previous_decisions[key] = old['is_real']
    catalog = out_dir / f'{night}_unknown_review_candidates.json'
    atomic_json(catalog, rows)
    measurements = {r['row_sha256']: r for r in morphology['candidates']}
    review_ades_fits, review_ades_rows, digest2_report = write_review_ades_fits(args, catalog, out_dir)
    review_full_fits, review_full_rows = write_review_detail_fits(args, rows, out_dir)

    if 'pointing_check' in morphology:
        pointing_summary = morphology['pointing_check']
        pointing = {safe_trk_sub(row): measurements[row_hash(row)]['pointing_check'] for row in rows}
    else:
        # Archived, already screened nights retain their original selection.
        pointing, pointing_summary = pointing_diagnostics(
            review_full_fits, Path(args.root_out) / night / "mask_gaia",
            [safe_trk_sub(row) for row in rows])
    copied = 0
    missing = 0
    review_rows: list[dict[str, Any]] = []
    manifest_rows: list[dict[str, Any]] = []
    selected_gifs = set()

    for row in rows:
        linkage_id = int(row["linkage_id"])
        trk_sub = safe_trk_sub(row)
        src_gif = plot_dir / gif_name_for_link(night, linkage_id)
        dst_gif_name = f"{trk_sub}_link{linkage_id:04d}_{night}.gif"
        dst_gif = gif_out_dir / dst_gif_name
        selected_gifs.add(dst_gif_name)
        if src_gif.exists():
            shutil.copy2(src_gif, dst_gif)
            copied += 1
            gif_status = "copied"
        else:
            missing += 1
            gif_status = "missing"

        measurement = measurements[row_hash(row)]
        review_rows.append({"tracklet_id": trk_sub, "is_real": previous_decisions.get(trk_sub, '')})
        manifest_rows.append(
            {
                "tracklet_id": trk_sub,
                "pointing_check": pointing[trk_sub],
                "morphology_status": measurement['status'],
                "morphology_reason": measurement.get('reason', ''),
                "digest2": digest2_report["scores"].get(trk_sub),
                "linkage_id": linkage_id,
                "gif": str(dst_gif.relative_to(out_dir)) if src_gif.exists() else "",
                "source_gif": str(src_gif),
                "gif_status": gif_status,
                "n_obs": row.get("n_obs"),
                "n_tracklets": row.get("n_tracklets"),
                "rms_arcsec": row.get("rms_arcsec"),
                "a_au": row.get("a_au"),
                "ecc": row.get("ecc"),
                "inc_deg": row.get("inc_deg"),
                "tracklet_ids": split_semicolon(row.get("tracklet_ids")),
                "image_names": split_semicolon(row.get("image_names")),
                "objids": split_semicolon(row.get("objids")),
                "mjds": split_semicolon(row.get("mjds")),
                "ras_deg": split_semicolon(row.get("ras_deg")),
                "decs_deg": split_semicolon(row.get("decs_deg")),
            }
        )

    with review_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["tracklet_id", "is_real"])
        writer.writeheader()
        writer.writerows(review_rows)

    # Keep the two-column voting file unchanged. Diagnostics are separate.
    diagnostics = out_dir / f"{night}_pointing_check.csv"
    columns = ["tracklet_id", "linkage_id", "status", "extra", "correlation",
               "span_px", "reverse_rms_px", "pointing_arcsec", "linear_arcsec",
               "pointing_train", "linear_train", "error", "radius_px", "extra_span_min", "reverse_limit_px"]
    with diagnostics.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        for entry in manifest_rows:
            writer.writerow({"tracklet_id": entry["tracklet_id"], "linkage_id": entry["linkage_id"],
                             **entry["pointing_check"]})

    manifest = {
        "night": night,
        "pointing_check": pointing_summary,
        "morphology_policy": morphology['policy']['version'],
        "review_routing_policy": ROUTING_VERSION,
        "morphology_report_sha256": digest(paths_for(night, processed_root)['report'].read_bytes()),
        "morphology_counts": morphology['counts'],
        "morphology_report": str(paths_for(night, processed_root)['report']),
        "morphology_quarantine": str(paths_for(night, processed_root)['quarantine']),
        "catalog": str(catalog),
        "source_catalog": str(source_catalog),
        "plot_dir": str(plot_dir),
        "out_dir": str(out_dir),
        "review_csv": str(review_csv),
        "review_ades_fits": review_ades_fits,
        "review_ades_rows": review_ades_rows,
        "review_full_fits": review_full_fits,
        "review_full_rows": review_full_rows,
        "n_catalog_rows": len(rows),
        "n_gifs_copied": copied,
        "n_gifs_missing": missing,
        "rows": manifest_rows,
    }
    manifest_json.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Refreshed packages must not retain rejected GIFs for glob-based viewers.
    stale = [p for p in gif_out_dir.glob('*.gif') if p.name not in selected_gifs]
    if stale:
        import tempfile
        backup = Path(tempfile.mkdtemp(prefix=f'{night}_excluded_gifs_', dir=out_dir.parent))
        for path in stale:
            shutil.move(str(path), str(backup / path.name))

    tar_path = ""
    if args.make_tar:
        tar_file = out_root / f"{night}_unknown_review.tar.gz"
        tar_file.parent.mkdir(parents=True, exist_ok=True)
        with tarfile.open(tar_file, "w:gz") as tf:
            tf.add(out_dir, arcname=out_dir.name)
        tar_path = str(tar_file)

    return {
        "night": night,
        "out_dir": str(out_dir),
        "review_csv": str(review_csv),
        "manifest_json": str(manifest_json),
        "review_ades_fits": review_ades_fits,
        "review_ades_rows": review_ades_rows,
        "review_full_fits": review_full_fits,
        "review_full_rows": review_full_rows,
        "tar": tar_path,
        "n_catalog_rows": len(rows),
        "n_gifs_copied": copied,
        "n_gifs_missing": missing,
    }


def build_argparser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description="Package unknown-link GIFs and create a two-column human-review CSV.")
    ap.add_argument("night", help="Target night in YYYYMMDD format")
    ap.add_argument("--processed-root", default="/processed1")
    ap.add_argument("--root-out", default="/pipeline/xiaoyunao/data/heliolincrr")
    ap.add_argument("--plot-root", default="/pipeline/xiaoyunao/heliolincrr/plots")
    ap.add_argument("--out-root", default="/pipeline/xiaoyunao/heliolincrr/review_packages")
    ap.add_argument("--out-dir", default="")
    ap.add_argument("--catalog", default="", help="Default: /processed1/<night>/L4/<night>_unknown_links.json")
    ap.add_argument("--make-tar", action="store_true", help="Also write <night>_unknown_review.tar.gz under out-root")
    ap.add_argument('--refresh-if-needed', action='store_true',
                    help='Refresh stale unsent packages; preserve prior decisions and submitted history')
    return ap


def refresh_package(args: argparse.Namespace) -> dict:
    night = str(args.night)
    root = Path(args.processed_root)
    report = read_current_report(night, root)
    out_dir = Path(args.out_dir) if args.out_dir else Path(args.out_root) / night
    manifest = out_dir / f'{night}_unknown_review_manifest.json'
    if manifest.exists():
        old = json.loads(manifest.read_text())
        report_hash = digest(paths_for(night, root)['report'].read_bytes())
        if (old.get('review_routing_policy') == ROUTING_VERSION and
                old.get('morphology_report_sha256') == report_hash):
            return {'night': night, 'status': 'current', 'n_catalog_rows': old['n_catalog_rows']}
        from digest2_pipeline import guard_legacy
        l4 = paths_for(night, root)['raw'].parent
        ledger = l4 / f'{night}_unknown_mpc_batches.json'
        if ledger.exists() and json.loads(ledger.read_text()).get('batches'):
            return {'night': night, 'status': 'preserved_submission_history'}
        try:
            guard_legacy(night, l4)
        except RuntimeError:
            return {'night': night, 'status': 'preserved_submission_history'}
        # Preserve all prior files, including decisions for newly rejected rows.
        import tempfile
        backup = Path(tempfile.mkdtemp(prefix=f'{night}_before_review_routing_',
                                       dir=out_dir.parent))
        shutil.copytree(out_dir, backup / night)
    return build_package(args)


def main() -> None:
    args = build_argparser().parse_args()
    result = refresh_package(args) if args.refresh_if_needed else build_package(args)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
