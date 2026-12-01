"""Run the existing Schmidt L1/L2 pipeline against archival gaps in a private root."""
from __future__ import annotations

import argparse
from datetime import date
import json
import os
from pathlib import Path
import re
import subprocess

from inventory import AUXILIARY, frame_metadata, get_header, indexed, save_json


PRODUCTION = Path("/pipeline/smtpipeline")
RAW = Path("/raw1")
L1_ARCHIVE = Path("/processed1")
CAL_NAMES = ("bias.fits.gz", "flat.fits.gz", "badpixel.fits.gz")
GAP_STORAGE = Path("/pipeline/xiaoyunao/fastmove/recovery")
DATE = re.compile(r"\d{8}")


def paths_for(today, root):
    night = root / today
    for p in ("L1", "L2", "CAL", "subscan/CAL", "subscan/OBJ", "working"):
        (night/p).mkdir(parents=True, exist_ok=True)
    return night


def cal_sources():
    years = (p for p in L1_ARCHIVE.iterdir() if DATE.fullmatch(p.name))
    return sorted(p for p in years if p.is_dir() and all((p/"CAL"/n).is_file() for n in CAL_NAMES)
                  and (p/"parameter.json").is_file())


def good_date(value):
    return date.fromisoformat(value)


def stage_calibration(night, available, root):
    isolated = paths_for(night, root)
    destination = isolated/"parameter.json"
    exact_sources = {p.name:p for p in available}
    if night in exact_sources:
        best = exact_sources[night]
    else:
        best = min(available,key=lambda c:(abs((good_date(c.name)-good_date(night)).days), c.name > night))
    # A completed pilot with its independently rebuilt calibration is authoritative.
    if destination.exists() and (isolated/"recovery_calibration.json").exists():
        return
    array = json.loads((best/"parameter.json").read_text())
    cal_path = best/"CAL"
    if night == "20260312" and all((isolated/"CAL"/n).is_file() for n in CAL_NAMES):
        array = json.loads((isolated/"parameter_filtered.json").read_text())
        cal_path = isolated/"CAL"
        best = isolated
    for key, value in (("BAD PIXEL MAP PATH", isolated/"CAL"),):
        array["IMAGE"][key] = str(value)
    for key in ("BIAS","DARK","FLAT"):
        array["IMAGE"][key]["OUTPUT PATH"] = str(isolated/"CAL")
    for key in array["IMAGE"]["SCI"]:
        array["IMAGE"]["SCI"][key] = str(isolated/"L1") if key=="OUTPUT PATH" else []
    array["ASTROMETRY"]["OUTPUT FILE PATH"] = str(isolated/"L1")
    for key in ("WCS FOLDER PATH", "WORK FOLDER PATH"):
        array["FLUX CALIBRATION"][key] = str(isolated/"L1")
    array["PHOTOMETRY"]["INPUT FOLDER PATH"] = str(isolated/"L1")
    array["PHOTOMETRY"]["OUTPUT FOLDER PATH"] = str(isolated/"L2")
    array["GENERAL"]["CLEAR TEMP FILE"] = True
    for name in CAL_NAMES:
        target = isolated/"CAL"/name
        if not target.exists():
            target.symlink_to(cal_path/name)
    save_json(destination,array)
    save_json(isolated/"recovery_calibration.json",dict(night=night,calibration_night=best.name,
        bias=str(cal_path/"bias.fits.gz"),flat=str(cal_path/"flat.fits.gz"),badpixel=str(cal_path/"badpixel.fits.gz")))


def raw_path(night,key):
    for directory in (RAW/night/"OBJ",RAW/night):
        candidate=directory/(key+".fits")
        if candidate.exists():
            return candidate
    return None


def check_raw(path):
    h=get_header(path,True)
    if h.get("IMAGETYP","").upper()!="LIGHT":
        return "not_a_science_exposure"
    if h.get("EXPOSURE", h.get("EXPTIME",0)) <= 0:
        return "invalid_raw_exposure"
    # The science raw FITS primary array must be present before attempting overscan.
    pixels = int(h["NAXIS1"])*int(h["NAXIS2"])
    if path.stat().st_size < 2880 + pixels*abs(int(h["BITPIX"]))//8:
        return "incomplete_raw_image"
    return "ok"


def prepare(inventory, root, manifest, exclusions, nights=None):
    available=cal_sources()
    rows=[]
    skipped=[]
    for p in sorted(inventory.glob("????????.json")):
        night=p.stem
        if nights and night not in nights:
            continue
        table=json.loads(p.read_text())
        if table["status"]=="declared_invalid":
            continue
        missing=set(table["raw_without_l1"])
        missing.update(key for key, _ in table["errors"] if not AUXILIARY.search(key))
        missing.update(key for key, _ in table["excluded"] if not AUXILIARY.search(key))
        missing.update(f["key"] for f in table["frames"] if not f["l2"])
        ready=[]
        for key in sorted(missing):
            if key.startswith("OBJ_test_"):
                skipped.append([night,key,"telescope_pointing_test"])
                continue
            if key=="OBJ_MP_0164_0163" and night=="20260206":
                continue
            source=raw_path(night,key)
            if source is None:
                skipped.append([night,key,"raw_unavailable"])
                continue
            try:
                reason=check_raw(source)
            except (ValueError,OSError,KeyError) as exc:
                reason=f"raw_header_error:{exc}"
            if reason=="ok":
                ready.append((night,key,str(source)))
            else:
                skipped.append([night,key,reason])
        if ready:
            stage_calibration(night,available,root)
        rows.extend(ready)
    manifest.write_text("".join("\t".join(r)+"\n" for r in rows))
    save_json(exclusions,skipped)
    print("raw recovery",len(rows),"images",len({row[0] for row in rows}),"nights",
          len(skipped),"skipped/test",flush=True)


def process(root, master, line):
    night,key,source=master.read_text().splitlines()[line].split("\t")
    night_dir=root/night
    out=night_dir/"working"/key
    out.mkdir(parents=True,exist_ok=True)
    log_path=out/"calibration.log"
    report=out/"receipt.json"
    if report.exists() and json.loads(report.read_text()).get("status")=="recovered":
        return
    l1=night_dir/"L1"/(key+".fits.gz")
    l2=night_dir/"L2"/(key+"_cat.fits.gz")
    if not(l1.exists() and l2.exists()):
        original_overscan=L1_ARCHIVE/night/"subscan"/"OBJ"/(key+".fits.gz")
        target=night_dir/"subscan"/"OBJ"/original_overscan.name
        if original_overscan.is_file() and not target.exists():
            try:
                target.symlink_to(original_overscan)
            except FileExistsError:
                pass
        env=dict(os.environ,PYTHONPATH="/pipeline")
        with log_path.open("a") as handle:
            result=subprocess.run([os.sys.executable,str(PRODUCTION/"main.py"),source,"1",str(root),"CCD9k"],
                                  cwd=out,env=env,stdout=handle,stderr=subprocess.STDOUT,check=False)
        if result.returncode:
            save_json(report,dict(night=night,key=key,status="pipeline_error",exit_code=result.returncode))
            raise SystemExit(result.returncode)
    status="recovered"
    details=None
    if l1.exists() and l2.exists():
        try:
            meta=frame_metadata(key,l1,l2,Path(source))
            if meta["wcs_s"] not in (0,None):
                status="failed_astrometry"
                details=meta["wcs_s"]
        except (OSError,ValueError,TypeError,KeyError) as exc:
            status="calibration_error"
            details=str(exc)
    else:
        status="pipeline_missing_pair"
    save_json(report,dict(night=night,key=key,status=status,detail=details))
    print(night,key,status,flush=True)


def main():
    p=argparse.ArgumentParser()
    sub=p.add_subparsers(dest="mode",required=True)
    a=sub.add_parser("prepare")
    a.add_argument("inventory",type=Path)
    a.add_argument("root",type=Path)
    a.add_argument("manifest",type=Path)
    a.add_argument("skip",type=Path)
    a.add_argument("--nights",nargs="*")
    b=sub.add_parser("run")
    b.add_argument("root",type=Path)
    b.add_argument("manifest",type=Path)
    b.add_argument("line",type=int)
    args=p.parse_args()
    if args.mode=="prepare":
        prepare(args.inventory,args.root,args.manifest,args.skip,args.nights)
    else:
        process(args.root,args.manifest,args.line)


if __name__=="__main__":
    main()
