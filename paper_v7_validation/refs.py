import json, requests, io, zipfile, bs4, re, time, hashlib
import pandas as pd
from urllib.parse import quote
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from datetime import date

targets = {92554: "2000 OK38", 197072: "2003 UJ167"}
sources = {
    "lcdb": "https://www.minorplanet.info/datazips/LCLIST_PUB_CURRENT.zip",
    "public": "https://www.minorplanet.info/datazips/LCLIST_PUB_2023OCT.zip",
    "damit": "https://damit.cuni.cz/projects/damit/exports/table/asteroids",
    "TESS": "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FA%2BA%2F693%2FA66&-out.max=unlimited",
    "ZTF_TESS": "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FAJ%2F168%2F181&-out.max=unlimited",
}
for name in ["spin_results", "spin_results_partial"]:
    sources[name] = "https://zenodo.org/records/22812438/files/" + name + "?download=1"
for n, v in targets.items():
    sources[f"MP3C{n}"] = "https://mp3c.oca.eu/bodies/" + quote(v) + "/"
    sources[f"SBDB{n}"] = (
        f"https://ssd-api.jpl.nasa.gov/sbdb.api?sstr={n}&phys-par=true&alt-des=true"
    )


def fetch(item):
    k, url = item
    out = []
    for n, name in targets.items():
        if k[-1].isdigit() and not k.endswith(str(n)):
            continue
        rec = dict(source=k, number=n, url=url, queried=date.today().isoformat())
        out.append(rec)
        try:
            if len(out) == 1:
                f = Path("private/" + k + ".dat")
                if not f.exists():
                    r = requests.get(url, timeout=45)
                    r.raise_for_status()
                    f.write_bytes(r.content)
            b = f.read_bytes()
            rec.update(sha256=hashlib.sha256(b).hexdigest(), bytes=len(b))
            if k.startswith("SBDB"):
                t = json.loads(b)
                assert name in t["object"]["fullname"]
                rec["alias"] = str(t["object"]["des_alt"])
                matches = [str(x) for x in t["phys_par"] if "rot" in x["name"]]
            elif k.startswith("MP3C"):
                s = bs4.BeautifulSoup(b, "html.parser").get_text(" ", strip=True)
                m = re.search("Rotational Period (.*?)Period quality", s)
                assert str(n) in s and m
                matches = [m[1].strip()] if m[1].strip() else []
            elif k in ("lcdb", "public"):
                z = zipfile.ZipFile(io.BytesIO(b))
                keys = [
                    p
                    for p in z.namelist()
                    if p.lower().endswith(
                        (
                            "summary_pub.txt",
                            "details_pub.txt",
                            "ambiguous_pub.txt",
                            "spinaxis_pub.txt",
                        )
                    )
                ]
                assert len(keys) == 4
                matches = [
                    a.decode("latin1").rstrip()
                    for f in keys
                    for a in z.open(f)
                    if a[:7].strip() == str(n).encode()
                ]
            else:
                col = "number" if k == "damit" else "ast" if k.startswith("spin") else "MPC"
                q = pd.read_csv(
                    io.BytesIO(b),
                    sep={"number": ",", "ast": r"\s+", "MPC": "\t"}[col],
                    comment="#",
                    low_memory=False,
                )
                assert len(q) > 100
                if k == "ZTF_TESS":
                    assert len(q) == 1625
                rec["rows"] = len(q)
                matches = [
                    " ".join(v)
                    for v in q[pd.to_numeric(q[col], errors="coerce") == n].astype(str).values
                ]
            rec["result"] = " | ".join(matches)[:500] or "no period row"
        except Exception as e:
            rec["result"] = "unverified " + type(e).__name__
            if len(out) > 1 and isinstance(e, FileNotFoundError):
                rec["result"] = out[0]["result"]
    return out


with ThreadPoolExecutor(4) as pool:
    d = pd.DataFrame(sum(pool.map(fetch, sources.items()), []))
    d.to_csv("tables/references.csv", index=False)
    print(d[["source", "number", "result"]])

z = pd.read_csv("annual/period_analysis/annual_20261218/census/all855.csv")
z[z.number.isin(targets)][
    [
        "number",
        "name",
        "ref_source",
        "ref_h",
        "lcdb_summary",
        "lcdb_details",
        "lcdb_ambiguous",
        "lcdb_spinaxis",
        "tess2025",
        "ztf_tess2024",
        "survey2026",
        "partial2026",
        "damit_h",
        "mp3c",
        "mp3c_url",
    ]
].to_csv("tables/locked.csv", index=False)
