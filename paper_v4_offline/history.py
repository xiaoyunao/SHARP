"""Export only the permitted historical votes needed for the member join."""

import os, json, csv, gzip
from pathlib import Path

skip = {(r["night"], r["trk_sub"]) for r in csv.DictReader(open("private/skip.csv"))}
with gzip.open("private/hist.csv.gz", "wt") as f:
    w = csv.writer(f)
    w.writerow("night trk_sub decision image_name objID catalog_bad psf_bad".split())
    for p in sorted(Path(os.environ["VOTES"]).glob("*.json")):
        a = json.loads(p.read_text())
        for c in a["candidates"]:
            if (str(a["night"]), c["trk_sub"]) in skip:
                continue
            for o in c["observations"]:
                w.writerow(
                    [
                        a["night"],
                        c["trk_sub"],
                        c["status"],
                        *[
                            o.get(x)
                            for x in ["image_name", "objID", "catalog_bad", "psf_bad"]
                        ],
                    ]
                )
with gzip.open("private/old.csv.gz", "wb") as f:
    for p in sorted((Path(os.environ["A"]) / "control").glob("*.csv")):
        f.write(p.read_bytes())
