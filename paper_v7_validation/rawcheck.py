"""Trace selected extrema and near-zero control pairs. Scratch arrays only."""

from collect import *
import hashlib

src = Path("/pipeline/backup/smtpipeline_20261130")
sys.path.insert(0, str(src))
import ccd9k as camera


def inputs():
    a = pd.read_parquet("private/pairs.parquet")
    a = a[(a.cls == "field") & a.W.between(13, 17.5)].copy()
    a["d"] = a.mag1 - a.mag2
    b = (
        a.groupby(["eid1", "eid2"])
        .d.agg(["median", "size"])
        .query("size>=8")
        .sort_values("median")
    )
    for year in [False, True]:
        u = b[(l.loc[b.index.get_level_values(0), "night_id"].values >= 20260901) == year]
        for code, tab in [
            ("low", u),
            ("high", u.iloc[::-1]),
            ("near", u.loc[u["median"].abs().sort_values().index]),
        ]:
            for (i, j), r in tab.iterrows():
                n = str(l.at[i, "night"])
                folder = Path("/raw1") / ("2025" if n.startswith("2025") else "") / n / "OBJ"
                if all((folder / l.at[t, "file_name"]).exists() for t in [i, j]) and all(
                    (root(i) / "CAL" / f).exists() for f in ["bias.fits.gz", "flat.fits.gz"]
                ):
                    yield i, j, folder, code, r["median"]
                    break


def run():
    rows = []
    for i, j, folder, code, value in inputs():
        try:
            bias = fits.getdata(root(i) / "CAL/bias.fits.gz", "IMG")
            flat = fits.getdata(root(i) / "CAL/flat.fits.gz", "IMG")
            for t in [i, j]:
                name = l.at[t, "file_name"]
                data = fits.getdata(folder / name).astype("f4")
                overs = [np.median(data[s]) for s in camera.rowoc_sec]
                detrend = camera.subtract_overscan(data)
                image = fits.getdata(root(t) / "L1" / (name + ".gz"), "IMG")
                print(t, code, value, flush=True)
                for k, sl in enumerate(camera.imgtrim_sec):

                    def sub(a):
                        return a[sl][::8, ::8]

                    z = (sub(detrend) - sub(bias)) / sub(flat)
                    dif = z - sub(image)
                    rows.append(
                        dict(
                            eid=t,
                            pair=i,
                            group=code,
                            delta=value,
                            night=l.at[t, "night_id"],
                            channel=k + 1,
                            os=overs[k],
                            bias=np.nanmedian(sub(bias)),
                            flat=np.nanmedian(sub(flat)),
                            sky=np.nanmedian(sub(image)),
                            abs50=np.nanmedian(abs(dif)),
                            abs95=np.nanpercentile(abs(dif), 95),
                        )
                    )
                del data, image, detrend
                pd.DataFrame(rows).to_csv("tables/stages.csv", index=False)
        except Exception:
            print(traceback.format_exc()[-420:])


if __name__ == "__main__":
    run()
