"""Change one XObject. Assert byte-identical page commands and unchanged cutouts."""

from pathlib import Path
import zlib, shutil, subprocess, json
import numpy as np
import pandas as pd
from PIL import Image
from pypdf import PdfReader, PdfWriter
from pypdf.generic import NameObject, NumberObject
import matplotlib.pyplot as plt
from annual import P, T, A

src = A / "figures/fig01_exposure.pdf"
dst = Path("figures/fig01_exposure.pdf")
w = PdfWriter(clone_from=src)
im = w.pages[0]["/Resources"]["/XObject"]["/Im1"]
img = Image.open(P / "sky.png").convert("L")
assert img.size == (im["/Width"], im["/Height"]) == (1589, 1592)
im[NameObject("/ColorSpace")] = NameObject("/DeviceGray")
im[NameObject("/BitsPerComponent")] = NumberObject(8)
im[NameObject("/Filter")] = NameObject("/FlateDecode")
im.pop("/DecodeParms", None)
im._data = zlib.compress(img.tobytes())
w.write(dst)
old, new = [PdfReader(file).pages[0] for file in [src, dst]]
assert old.get_contents().get_data() == new.get_contents().get_data()
assert old.mediabox == new.mediabox
for k in ["/Im2", "/Im3", "/Im4", "/Im5"]:
    assert (
        old["/Resources"]["/XObject"][k].get_data()
        == new["/Resources"]["/XObject"][k].get_data()
    )
report = {}
# Determine actual rasterized support including pixel rounding at the clip edge.
probes = []
for value in [0, 255]:
    im._data = zlib.compress(bytes([value]) * img.width * img.height)
    dest = P / f"probe{value}.pdf"
    w.write(dest)
    probes.append(dest)
for dpi in (150, 300):
    pix = []
    for i, file in enumerate([src, dst] + probes):
        pref = str(P / ("render" + str(i)))
        subprocess.run(
            ["pdftoppm", "-r", str(dpi), "-singlefile", "-png", str(file), pref],
            check=True,
        )
        pix.append(np.array(Image.open(pref + ".png")))
    delta = np.any(pix[0] != pix[1], axis=-1)
    yy, xx = np.where(delta)
    footprint = np.any(pix[2] != pix[3], axis=-1)
    rr, cc = np.where(footprint)
    # Rectangle clipped to the original axes, including partially covered edge pixels.
    y0 = int(np.floor((float(old.mediabox.height) - 1.72315 - 520.7425) * dpi / 72))
    y1 = int(np.ceil((float(old.mediabox.height) - 1.72315) * dpi / 72))
    x1 = int(np.ceil(519.84 * dpi / 72))
    report[dpi] = dict(
        width=delta.shape[1],
        height=delta.shape[0],
        changed=int(delta.sum()),
        outside=int((delta & ~footprint).sum()),
        nominal_clip=[0, y0, x1, y1],
        rendered_support=list(map(int, [cc.min(), rr.min(), cc.max(), rr.max()])),
        bounds=list(map(int, [xx.min(), yy.min(), xx.max(), yy.max()])),
    )
    print(report[dpi])
    assert report[dpi]["outside"] == 0
(T / "fig01_diff.json").write_text(json.dumps(report, indent=2))
for k in ["channel_geometry", "channel_photometry", "seams", "centers"]:
    shutil.copyfile(P / (k + ".csv"), T / (k + ".csv"))
c = pd.read_csv(T / "channel_photometry.csv")
s = pd.read_csv(T / "seams.csv")
fig, ax = plt.subplots(2, 2, figsize=(9, 5.4), layout="constrained")
ch = c.channel
for key, col, txt in [
    ("before", "#b05d31", "Original"),
    ("after", "#116486", "Sky-subtracted"),
]:
    sky = c[key + "_med"]
    ax[0, 0].plot(ch, sky - np.median(sky), ".-", color=col, label=txt)
    ax[0, 1].plot(ch, c[key + "_mad_sigma"], ".-", color=col)
    ax[1, 0].plot(np.arange(1, 9), s[key], "o-", color=col)
ax[0, 0].legend(frameon=False, fontsize=8)
ax[1, 1].errorbar(
    ch,
    c.delta_mag * 1000,
    yerr=c.delta_mag_mad_sigma * 1000,
    fmt="o",
    ms=4,
    color="#116486",
)
for a, lab in zip(
    ax.flat,
    [
        "Relative sky level (ADU)",
        "Robust sky scatter (ADU)",
        "Sky step across seam (ADU)",
        "Stellar aperture change (mmag)",
    ],
):
    a.set_ylabel(lab, fontsize=9)
    a.set_xlabel("Channel")
    a.set_xticks(np.arange(1, 17, 2))
    a.grid(axis="y", alpha=0.22)
    a.spines[["top", "right"]].set_visible(False)
ax[1, 0].set_xticks(np.arange(1, 9))
ax[1, 0].set_xlabel("Vertical seams 1–7 and horizontal seam 8")
fig.savefig("figures/fig01_qa.pdf")
