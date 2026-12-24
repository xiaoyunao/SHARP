"""Private review only. Never publish the image montage."""

from prep import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import median_filter

for k, d in pd.read_csv("tables/epochs.csv").sort_values("emit").groupby("number"):
    nrow = int(np.ceil(len(d) / 10))
    fig, axes = plt.subplots(nrow, 10, figsize=(12, nrow * 1.27), squeeze=False)
    for ax in axes.flat:
        ax.axis("off")
    p = pd.read_parquet("private/epochs.parquet").set_index("input_row")
    for ax, t in zip(axes.flat, d.itertuples()):
        a = np.load(f"private/cat/{t.eid}.npz")
        f = np.load(f"private/chips/{t.eid}.npz")
        ix = np.flatnonzero(a["objID"] == int(p.loc[t.input_row, "obj_id"])).item()
        ii = np.flatnonzero(f["ix"] == ix).item()
        z = f["patch"][ii].astype(float)
        z[f["bad"][ii]] = np.nan
        v = z - np.nanmedian(z)
        s = 1.4826 * np.nanmedian(abs(v))
        ax.imshow(np.arcsinh(v / max(1, s)), origin="lower", vmin=-1.1, vmax=3.4, cmap="gray_r")
        ax.plot([18, 18], [27, 32], lw=0.8, c="tab:red")
        ax.set_title(str(t.eid), fontsize=8, pad=1)
    fig.subplots_adjust(left=0.005, right=0.995, top=0.97, bottom=0.005, wspace=0.01, hspace=0.2)
    fig.savefig(f"private/track{k}.png", dpi=95)
    plt.close(fig)
