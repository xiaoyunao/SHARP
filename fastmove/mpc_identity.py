"""Resolve candidate names and permanent numbers using MPC's batch identifier API."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import requests


URL = "https://data.minorplanetcenter.net/api/query-identifier"
FIELDS = ("found", "name", "permid", "packed_permid", "iau_designation",
          "unpacked_primary_provisional_designation", "packed_primary_provisional_designation")


def resolve(manifest, out):
    objects = set(json.loads(manifest.read_text())["objects"])
    catalog = json.loads(out.read_text()) if out.exists() else {}
    missing = sorted(objects-catalog.keys())
    with requests.Session() as session:
        session.headers["User-Agent"] = "SHARP-fastmove/1.0 (https://github.com/xiaoyunao)"
        for start in range(0,len(missing),40):
            batch=missing[start:start+40]
            for attempt in range(3):
                try:
                    response=session.get(URL,json={"ids":batch},timeout=(9,40))
                    response.raise_for_status()
                    values=response.json()
                    if set(batch)!=set(values):
                        raise ValueError("MPC did not return all requested identifiers")
                    catalog.update({o:{field:value.get(field) for field in FIELDS}
                                    for o,value in values.items()})
                    break
                except (requests.RequestException,ValueError):
                    if attempt==2:
                        raise
                    time.sleep(4*2**attempt)
            tmp = out.with_suffix(".tmp")
            tmp.write_text(json.dumps(catalog, ensure_ascii=False, separators=(",",":")))
            tmp.replace(out)
            print("MPC identities",len(catalog),"/",len(objects),flush=True)
    print("MPC recognized",sum(catalog[o].get("found")==1 for o in objects),
          "numbered",sum(bool(catalog[o].get("permid")) for o in objects),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("manifest",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    resolve(a.manifest,a.out)
