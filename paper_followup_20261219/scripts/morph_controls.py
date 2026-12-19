"""Historical morphology reports plus a new, separate same-field positive control."""

import pandas as pd
from pathlib import Path
import json
import unknown_morphology as m

base = Path(
    "/pipeline/xiaoyunao/data/heliolincrr/serial_morphology_replay_20261011/candidate_reports"
)
hist = []
for file in base.glob("*json"):
    report = json.loads(file.read_text())
    for c in report["candidates"]:
        for r in c["observations"]:
            keys = "image_name objID fwhm_ratio class_ann catalog_status catalog_bad psf_status psf_bad width_scale heldout_count heldout_width_median delta_chi2".split()
            hist.append(
                dict(
                    night=report["night"],
                    utc=report["created_utc"],
                    version=report["policy"]["version"],
                    trk_sub=c["trk_sub"],
                    linkage_id=c["linkage_id"],
                    decision=c["status"],
                    **{k: r.get(k) for k in keys}
                )
            )
pd.DataFrame(hist).to_csv("hist.csv.gz", index=False)
out = []
for r in pd.read_csv("control_input.csv", dtype={"night": str}).itertuples():
    tasks = [
        ("/data/processed/2025", r.night, name, [int(oid)])
        for name, oid in zip(r.image_names.split(";"), r.objids.split(";"))
    ]

    def assess(f, key):
        return [f(t)["observations"][str(t[-1][0])][key] for t in tasks]

    cat = assess(m.catalog_frame, "catalog_bad")
    psf = assess(m.psf_frame, "psf_bad") if m.majority(cat) == "normal" else []
    out.append(
        dict(
            sid=r.sid,
            dm=r.dm,
            dspeed=r.dspeed,
            catalog=m.majority(cat),
            psf=m.majority(psf),
            decision=m.decide(cat, psf),
        )
    )
    print(len(out), out[-1]["decision"], flush=True)
    pd.DataFrame(out).to_csv("controls.csv", index=False)
