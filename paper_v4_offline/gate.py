import os, json, csv
from pathlib import Path
from collections import Counter
from heliolincrr.gaia_candidate_gate import match_detections

data = json.loads(Path("private/arcs.json").read_text())
d = {(k, f, int(i)): (x, y, t) for h, k, q in data for t, x, y, f, i in q}
print(len(data), len(d))
a, _ = match_detections(d, os.environ["GAIA"], lambda p: None)
with open("private/gaia.csv", "w") as out:
    w = csv.writer(out)
    w.writerow(["member_hash", "gaia"])
    for h, k, q in data:
        c = Counter(j for t, x, y, f, i in q for j in a[k, f, i])
        w.writerow([h, max(c.values(), default=0) >= 2])
