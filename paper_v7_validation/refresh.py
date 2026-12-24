"""Targeted TESS queries and a byte-checked LCDB snapshot."""

import hashlib, requests, zipfile, io, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from datetime import date
import pandas as pd

url = "https://www.minorplanet.info/datazips/LCLIST_PUB_CURRENT.zip"


def refresh():
    data = Path("private/locked.zip").read_bytes()
    sha = hashlib.sha256(data).hexdigest()
    assert sha == "1a200680375897fbd62143572b2078137a0d42b170eabb764b1b1eef620640e2"
    z = zipfile.ZipFile(io.BytesIO(data))
    assert z.testzip() is None
    pieces = [(0, Path("private/range.bin"))] + [
        (int(f.name), f) for f in Path("private/public").glob("*") if f.name.isdigit()
    ]
    checked = 0
    for offset, f in pieces:
        if f.exists():
            v = f.read_bytes()
            assert data[offset : offset + len(v)] == v
            checked += len(v)
    rows = []
    for table in ["summary", "ambiguous", "details", "spinaxis"]:
        lines = [
            line for line in z.open("lc_" + table + "_pub.txt") if line[:7].strip().isdigit()
        ]
        assert len(lines) > 100
        for n in [92554, 197072]:
            matches = [v.decode("latin1").rstrip() for v in lines if int(v[:7]) == n]
            rows.append(
                dict(
                    number=n,
                    table=table,
                    version="2023-10-01",
                    url=url,
                    rows=len(lines),
                    hits=len(matches),
                    values=" | ".join(matches),
                    sha256=sha,
                    compared_bytes=checked,
                )
            )
    pd.DataFrame(rows).to_csv("tables/lcdb.csv", index=False)


def targeted():
    rows = []
    for n in [92554, 197072]:
        u = f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/693/A66&-out.max=100&MPC={n}"
        f = Path(f"private/TESS{n}.tsv")
        if not f.exists():
            r = requests.get(u, timeout=40)
            r.raise_for_status()
            f.write_bytes(r.content)
        txt = f.read_text()
        assert "#Column\tMPC" in txt and "Error=" not in txt and u in txt
        rows.append(
            dict(
                number=n,
                source="Vavilov 2025",
                url=u,
                result=(
                    "no row"
                    if not any(v.strip() and v[0] != "#" for v in txt.splitlines())
                    else "inspect rows"
                ),
                queried=date.today(),
                sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
            )
        )
    pd.DataFrame(rows).to_csv("tables/targeted.csv", index=False)


if __name__ == "__main__":
    targeted()
    refresh()
