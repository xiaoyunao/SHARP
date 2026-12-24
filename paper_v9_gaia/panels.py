"""Edit only two vector strokes in Figure 1. Render a separate L1 triplet."""

from pathlib import Path
import numpy as np, pandas as pd, pymupdf as pdf, re
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.colors import AsinhNorm

out = Path("manuscript/figures")
fig1 = pdf.open("private/original/figures/fig01_exposure.pdf")
page = fig1[0]
x = pd.read_csv("tables/fig01.csv")
marks = x[x.inset == "cross"]
assert len(marks) == 82 and x[x.inset != "cross"].keep.all()
# Keep the embedded artwork’s original detector-to-vector transform.
strokes = [
    z
    for z in page.get_drawings()
    if z["color"] and abs(z["color"][0] - 0.17647) < 0.001
]
xy = np.array(
    [
        [
            z["rect"].x0 + z["rect"].width / 2,
            page.rect.height - z["rect"].y0 - z["rect"].height / 2,
        ]
        for z in strokes
    ]
)
v = np.c_[marks.x_win_px, marks.y_win_px] * 519.84 / 9216 + [0, 1.72315]
dist = np.linalg.norm(v[:, None] - xy, axis=2)
assert ((dist < 0.001).sum(axis=1) == 2).all() and (
    (dist < 0.001).sum(axis=0) == 1
).all(), dist.min(axis=1).max()
bad = v[~marks.keep.values]
assert len(bad) == 1
n = 0


def omit(m):
    global n
    a, b, c, d = map(float, m.groups())
    if np.linalg.norm(bad[0] - [(a + c) / 2, (b + d) / 2]) < 0.001:
        n += 1
        return b""
    return m.group()


for i in page.get_contents():
    raw = fig1.xref_stream(i)
    new = re.sub(rb"([.\d]+) ([.\d]+) m ([.\d]+) ([.\d]+) l S", omit, raw)
    if new != raw:
        fig1.update_stream(i, new)
assert n == 2, n
fig1.save(out / "fig01_exposure.pdf")
img = np.load("private/triplet.npz")
z = img["images"]
ext = img["extent"]
a = pd.read_csv("tables/triplet.csv")
plt.rcParams.update(
    {
        "font.family": "Times New Roman",
        "font.size": 12,
        "pdf.fonttype": 42,
        "axes.linewidth": 0.5,
    }
)
fig, axes = plt.subplots(1, 3, figsize=(9.25, 3.05))
fig.subplots_adjust(left=0.003, right=0.997, bottom=0.003, top=0.997, wspace=0.015)
from scipy.ndimage import gaussian_filter

z = gaussian_filter(
    z - np.nanmedian(z, axis=(1, 2), keepdims=True), sigma=(0, 1.05, 1.05)
)
med = np.nanmedian(z)
sig = 1.4826 * np.nanmedian(abs(z - med))
print("centers", np.nanmedian(z, axis=(1, 2)), med, sig)
for j, (ax, row) in enumerate(zip(axes, a.itertuples())):
    ax.imshow(
        z[j],
        origin="lower",
        extent=ext,
        interpolation="nearest",
        cmap="gray_r",
        norm=AsinhNorm(linear_width=5 * sig, vmin=med - 1.6 * sig, vmax=med + 22 * sig),
    )
    ax.set(xticks=[], yticks=[])
    for k, col, dx, dy, sgn in [
        ("g", "#b33b0c", -18, -1, -1),
        ("s", "#095c99", -17, -1, 1),
    ]:
        x, y = getattr(row, k + "x"), getattr(row, k + "y")
        ax.add_patch(Circle((x, y), 7, fill=False, color=col, lw=1.15))
        ax.text(
            x + dx,
            y + dy,
            "Star" if k == "s" else "Ghost",
            color=col,
            va="center",
            ha="center",
            fontsize=10.6,
            weight="bold",
        )
        if j != 1:
            tip = np.array([x + 13, y])
            delta = (
                np.array([getattr(row, "d" + k + "x"), getattr(row, "d" + k + "y")]) * 3
            )
            ax.annotate(
                "",
                xy=tip + delta / 2,
                xytext=tip - delta / 2,
                arrowprops=dict(
                    arrowstyle="-|>",
                    lw=1.6,
                    color=col,
                    shrinkA=0,
                    shrinkB=0,
                    mutation_scale=11,
                ),
            )
    ax.text(
        0.045,
        0.956,
        pd.Timestamp(row.mid_utc).round("s").strftime("%H:%M:%S UTC"),
        ha="left",
        va="top",
        transform=ax.transAxes,
        fontsize=11.1,
    )
    ax.plot(
        [ext[1] - 6 - 20 / row.scale, ext[1] - 6],
        [ext[2] + 6] * 2,
        color="black",
        lw=1.4,
    )
    ax.text(ext[1] - 6 - 10 / row.scale, ext[2] + 8, "20″", ha="center", fontsize=11.1)
for ax in axes:
    for label in ax.texts:
        if label.get_text():
            label.set_bbox(
                dict(facecolor="white", alpha=0.76, edgecolor="none", pad=1.3)
            )
fig.savefig(out / "annual/fig08_ghost.pdf", dpi=360)
fig.savefig("private/ghost.png", dpi=125)
# Tight layout varies by a few points as date tick labels change. Restore the
# supplied media boxes without resampling, scaling or moving any marks.
for name in ["fig06_orbits.pdf", "figB1_periods.pdf"]:
    f = out / "annual" / name
    original = pdf.open(Path("private/original/figures/annual") / name)
    with pdf.open(f) as d:
        d[0].set_mediabox(original[0].mediabox)
        assert all(
            w[0] > 0 and w[1] > 0 and w[2] < d[0].rect.width and w[3] < d[0].rect.height
            for w in d[0].get_text("words")
        )
        d.save("private/" + name)
    Path("private/" + name).replace(f)
