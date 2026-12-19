"""Recheck all additional pure eligible triples once, with frozen single-night Lambert settings."""

import csv, gzip
from pathlib import Path
from astropy.table import Table
from astropy.io import fits
from astropy.utils import iers
import numpy as np
from astropy.time import Time
import orbit_confirm_links as oc

iers.conf.auto_download = False
iers.earth_orientation_table.set(iers.IERS_A.open("paper_iers.all"))
mask = Path("/pipeline/xiaoyunao/data/heliolincrr")
fields = list(csv.DictReader(open("draw.csv")))
truth = {int(r["sid"]): r for r in csv.DictReader(open("truth.csv"))}
keys = {
    int(r["sid"]): int(r["field"])
    for r in csv.DictReader(gzip.open("stages.csv.gz", "rt"))
    if r["stage"] == "recovered" and truth[int(r["sid"])]["hit"] == "False"
}
print("new triples", len(keys))
with open("orbit_extra.csv", "w") as f:
    writer = csv.writer(f)
    writer.writerow(["sid", "fit_ok", "is_good", "rms", "max"])
    for i, (sid, k) in enumerate(keys.items()):
        obs = []
        for j in range(3):
            name = fields[k]["f" + str(j)]
            oid = int(truth[sid]["o" + str(j)])
            with fits.open(mask / fields[k]["night"] / "mask_gaia" / name) as h:
                t = h[1].data
                ix = np.flatnonzero(t["objID"] == oid)
                assert len(ix) == 1
                tm = (
                    Time(h[1].header["EXPSTA"], format="isot", scale="utc").mjd
                    + 15 / 86400
                )
                obs.append([tm, t["RA_Win"][ix[0]], t["DEC_Win"][ix[0]], name, oid])
        tab = Table(
            rows=[[str(j), *obs[j], *obs[j + 1]] for j in range(2)],
            names="tracklet_id mjd1 ra1 dec1 file1 objID1 mjd2 ra2 dec2 file2 objID2".split(),
        )
        oc._init_worker(
            oc.build_tracklet_index(tab),
            oc._pack_tracklets_arrays(tab),
            oc.earth_location_mpc327(),
            oc.build_hypos_default("single-night"),
            0.02,
            35.0,
            140.0,
            5.0,
            5.0,
            3.0,
            8.0,
            5.0,
            0.8,
            1.1,
            1.0,
        )
        summary, _ = oc._process_one_link_small((sid, np.array(["0", "1"])))
        assert summary is not None
        writer.writerow([sid, summary[4], summary[11], summary[8], summary[10]])
        if i % 50 == 0:
            print(i, summary[4], summary[11], flush=True)
            f.flush()
