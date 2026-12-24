"""Log only relative held-out positions on the existing flagged subset in this process."""

import ghosts as g, inspect
import heliolincrr.pointing_check as pc
import numpy as np, pandas as pd
from pathlib import Path

d = pd.read_csv("private/window.csv.gz", low_memory=False).query(
    "kind=='archive' and status=='likely' and linked"
)
g.want = set(d.member_hash)
src = inspect.getsource(pc.check)
src = (
    src.replace(
        "    def predict(design):", "    predictions=[]\n    def predict(design):"
    )
    .replace(
        "residual = design@coef - sky",
        "residual = design@coef - sky\n        predictions.append((design@coef)[:n])",
    )
    .replace(
        "result['status'] = 'likely'",
        "result['status'] = 'likely'\n            result['vectors']=np.column_stack([t[:n],sky[:n],*predictions])",
    )
)
exec(src, pc.__dict__)
rows = []
for night in d.night.unique():
    records, _ = g.run(g.old.A / "cache" / f"{night}.npz")
    for r in records:
        if "vectors" not in r:
            continue
        z = r["vectors"]
        for k, metric in [(3, "pointing_arcsec"), (5, "linear_arcsec")]:
            assert (
                abs(
                    np.sqrt(np.mean(np.sum((z[:, 1:3] - z[:, k : k + 2]) ** 2, axis=1)))
                    - r[metric]
                )
                < 0.001
            )
        for row in z:
            rows.append([r["member_hash"], *row])
out = pd.DataFrame(
    rows,
    columns="member_hash minutes east north pointing_E pointing_N linear_E linear_N".split(),
)
assert set(out.member_hash) == g.want
out.to_csv("private/positions.csv", index=False)
