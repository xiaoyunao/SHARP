"""Fold recovered exposures and their own science results into the year delivery."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import os

from inventory import frame_metadata, save_json


def read(path):
    return json.loads(path.read_text())


def frame_additions(run, recovery, corrected, combined, screen_inputs):
    combined.mkdir(parents=True,exist_ok=True)
    screen_inputs.mkdir(parents=True,exist_ok=True)
    tests = defaultdict(dict)
    for p in recovery.glob("????????/working/*/receipt.json"):
        receipt=read(p)
        tests[receipt["night"]][receipt["key"]]=receipt
    counts=Counter()
    for source in sorted((run/"inventory").glob("????????.json")):
        report=read(source)
        night=report["night"]
        new={}
        correction=corrected/source.name
        if correction.exists():
            for frame in read(correction)["frames"]:
                new[frame["key"]]=frame
        config=recovery/night/"recovery_calibration.json"
        calibration=read(config).get("calibration_night") if config.exists() else None
        for key,attempt in tests[night].items():
            status=attempt["status"]
            counts[status]+=1
            if status!="recovered":
                continue
            raw_path=next((p for p in (Path("/raw1")/night/"OBJ"/f"{key}.fits",
                                       Path("/raw1")/night/f"{key}.fits") if p.exists()),None)
            path=recovery/night
            f=frame_metadata(key,path/"L1"/f"{key}.fits.gz",path/"L2"/f"{key}_cat.fits.gz",raw_path)
            f["isolated_l1_l2_recovery"]=True
            f["calibration_night"]=calibration
            new[key]=f
        if new:
            partial = dict(report,frames=list(new.values()))
            save_json(screen_inputs/source.name,partial)
            existing={f["key"]:f for f in report["frames"]}
            existing.update(new)
            report["frames"]=list(existing.values())
            report["n_recovered"]=sum(bool(f.get("isolated_l1_l2_recovery")) for f in new.values())
            for column in ("raw_without_l1","l1_without_l2","l2_without_l1"):
                report[column]=[key for key in report[column] if key not in new]
            for column in ("errors","excluded"):
                report[column]=[value for value in report[column] if value[0] not in new]
            report["status"]="available"
        report["recovery_attempts"]={key: r["status"] for key,r in tests[night].items()}
        save_json(combined/source.name,report)
    print("recovery statuses",dict(counts),"updated nights",len(list(screen_inputs.glob("????????.json"))),flush=True)


def link_assets(source, to, candidate):
    for col in ("cutout_png","cutout_fits"):
        path=source/candidate[col]
        dest=to/candidate[col]
        dest.parent.mkdir(parents=True,exist_ok=True)
        if dest.exists():
            if path.samefile(dest):
                continue
            tmp=dest.with_suffix(dest.suffix+".incoming")
            os.link(path,tmp)
            os.replace(tmp,dest)
        else:
            os.link(path,dest)


def merge(base, extra, replacement_inv, out):
    daily=out/"nightly"
    daily.mkdir(parents=True,exist_ok=True)
    for p in sorted((base/"nightly").glob("????????.json")):
        night=p.stem
        report=read(p)
        replacement_input=replacement_inv/p.name
        extra_report=extra/"nightly"/p.name
        replacements=set()
        additions=dict(accepted=[],audit=[])
        if replacement_input.exists():
            replacements={x["key"] for x in read(replacement_input)["frames"]}
            if not extra_report.exists():
                raise FileNotFoundError(extra_report)
            additions=read(extra_report)
        original=[r for r in report["accepted"] if r["exposure_key"] not in replacements]
        audit=[r for r in report["audit"] if r["key"] not in replacements]+additions["audit"]
        for source,rows in ((base,original),(extra,additions["accepted"])):
            for candidate in rows:
                link_assets(source,out,candidate)
        segments=original+additions["accepted"]
        save_json(daily/p.name,dict(night=night,accepted=segments,audit=audit,
                                   counts=dict(Counter(r["status"] for r in audit))))


def main():
    parser=argparse.ArgumentParser()
    sub=parser.add_subparsers(dest="mode",required=True)
    p=sub.add_parser("inventory")
    for k in ("run","recovery","corrected","combined","screen_inputs"):
        p.add_argument(k,type=Path)
    p=sub.add_parser("products")
    for k in ("base","extra","replacement_inv","out"):
        p.add_argument(k,type=Path)
    args=parser.parse_args()
    if args.mode=="inventory":
        frame_additions(args.run,args.recovery,args.corrected,args.combined,args.screen_inputs)
    else:
        merge(args.base,args.extra,args.replacement_inv,args.out)


if __name__=="__main__":
    main()
