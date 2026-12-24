"""Special audit of the two raw replays outside tolerance."""

from rawcheck import *


def investigate():
    n = 20261010
    i = 46739
    cal = root(i) / "CAL"
    rows = []

    def read(f, name):
        with fits.open(f, memmap=False) as h:
            return h[name].data[:4616, 1152:2304].astype("f8")

    b = read(cal / "bias.fits.gz", "IMG")
    f = read(cal / "flat.fits.gz", "IMG")
    for i in [46739, 46744]:
        raw = fits.getdata(Path("/raw1") / str(n) / "OBJ" / l.at[i, "file_name"])
        data = camera.subtract_overscan(raw.astype("f8"))[:4616, 1152:2304]
        image = root(i) / "L1" / (l.at[i, "file_name"] + ".gz")
        with fits.open(image, memmap=False) as h:
            a = h["IMG"].data[:4616, 1152:2304].astype("f8")
            flag = h["FLG"].data[:4616, 1152:2304]
        for k, mask in [
            ("all", np.isfinite(a)),
            ("unflagged", flag == 0),
            ("outlier_flat", (f < 0.6) | (f > 1.4)),
            ("nominal_flat", (f >= 0.6) & (f <= 1.4)),
            ("positive", a > 0),
        ]:
            if not np.any(mask):
                continue
            err = abs(a - (data - b) / f)
            r = dict(
                eid=i,
                channel=2,
                subset=k,
                N=mask.sum(),
                flagged=(flag[mask] != 0).mean(),
                negative=(a[mask] < 0).mean(),
                badflat=(f[mask] < 0.01).mean(),
                large_error=(err[mask] > 0.1).mean(),
            )
            for key, q in [("bias", b), ("flat", f), ("counts", data), ("l1", a), ("error", err)]:
                for j, v in zip([5, 50, 95], np.nanpercentile(q[mask], [5, 50, 95])):
                    r[key + str(j)] = v
            rows.append(r)
    pd.DataFrame(rows).to_csv("tables/anomaly.csv", index=False)
    print(
        pd.DataFrame(rows)[
            ["eid", "subset", "N", "flagged", "negative", "badflat", "large_error", "error95"]
        ]
    )


if __name__ == "__main__":
    investigate()
