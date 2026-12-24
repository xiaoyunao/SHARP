#!/usr/bin/env python3
"""Draw the SHARP overview figures from the included tabular data."""
import astropy.units as u
import healpy as hp
import matplotlib

matplotlib.use("Agg")

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.coordinates import BarycentricMeanEcliptic, SkyCoord
from astropy.time import Time
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.path import Path
from matplotlib.ticker import MaxNLocator

from pathlib import Path as FilePath
DATA=FilePath(__file__).resolve().parent
ROOT=DATA
TABLES=DATA

BLUE, ORANGE, GREEN, GRAY = "#31678c", "#bd652e", "#36866c", "#64737e"
MAG = r"$g_{\rm aper}$ [mag]"
FONTS = ["Times New Roman", "Liberation Serif", "DejaVu Serif"]
ORBIT_STYLE = {
    "Main belt": ("o", "#17becf", .18, 5),
    "Outer belt / Hilda": ("s", "#f58518", .70, 12),
    "Jupiter Trojan region": ("D", "#54a24b", .72, 12),
    "Inner belt / Hungaria": ("^", "#b279a2", .72, 14),
    "Mars-crosser": ("v", "#e45756", .78, 14),
    "NEO (q < 1.3 AU)": ("*", "#ff9da6", .90, 25),
    "Distant (a ≥ 5.4 au)": ("P", "#d62728", .88, 24),
}
plt.rcParams.update({"font.family": "serif", "font.serif": FONTS, "font.size": 10,
                     "axes.titlesize": 11, "axes.labelsize": 10, "axes.linewidth": .8,
                     "figure.dpi": 150, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "legend.frameon": False})


def write(fig, name):
    path = ROOT.parent / "manuscript/figures/annual" / name
    for fmt in ("pdf",):
        fig.savefig(path.with_suffix(f".{fmt}"), dpi=300, bbox_inches="tight", pad_inches=.08)
    plt.close(fig)


def maps():
    v = pd.read_csv(DATA / "fig03_wcs_visits_icrs_nside512.csv.gz")
    z = pd.read_csv(DATA / "fig03_known_ecliptic_nside128.csv")
    vmap = np.zeros(hp.nside2npix(512), dtype="uint16")
    vmap[v.ring_pixel] = v.qualified_exposures
    zmap = np.zeros(hp.nside2npix(128), dtype="uint16")
    zmap[z.ring_pixel] = z.known_detections
    ecl = BarycentricMeanEcliptic(equinox=Time("J2000"))
    x = np.linspace(-180, 180, 1441)
    y = np.linspace(-90, 90, 721)
    lon, lat = np.meshgrid((x+180) % 360, y)
    p = SkyCoord(lon*u.deg, lat*u.deg, frame=ecl).icrs
    raw = vmap[hp.ang2pix(512, p.ra.deg, p.dec.deg, lonlat=True)]
    known = zmap[hp.ang2pix(128, lon, lat, lonlat=True)]
    equator = SkyCoord(np.linspace(0, 359.99, 3600)*u.deg, np.zeros(3600)*u.deg).transform_to(ecl)
    ex = np.deg2rad(equator.lon.deg-180)
    order = np.argsort(ex)
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 3.45), subplot_kw={"projection": "mollweide"},
                             layout="constrained")
    cmap = plt.get_cmap("rainbow").copy()
    cmap.set_bad(alpha=0)
    corners_x, corners_y = np.meshgrid(np.deg2rad(x), np.deg2rad(y))
    for ax, values, title, unit in zip(axes, [raw, known],
             ["(a) Qualified exposure footprints", "(b) Known-object associations"],
             ["Exposures per pixel (NSIDE 512)", "Associations per pixel (NSIDE 128)"]):
        mesh = ax.pcolormesh(corners_x, corners_y, np.ma.masked_equal(values, 0),
                             shading="nearest", cmap=cmap, norm=LogNorm(vmin=1, vmax=max(10, int(np.percentile(values[values>0], 99.5)))),
                             rasterized=True)
        ax.plot(ex[order], equator.lat.rad[order], color="#ed920c", lw=.9)
        ax.grid(alpha=.25)
        ax.set_xticks(np.deg2rad(np.arange(-120, 121, 60)))
        ax.set_xticklabels([r"60°", r"120°", r"180°", r"240°", r"300°"])
        ax.set_yticks(np.deg2rad([-60, -30, 0, 30, 60]))
        ax.tick_params(labelsize=8)
        ax.set_title(title, loc="left", pad=7)
        cb = fig.colorbar(mesh, ax=ax, orientation="horizontal", shrink=.66, pad=.08)
        cb.set_label(unit, fontsize=9)
    write(fig, "fig03_coverage_and_known_sky")



if __name__ == "__main__":

    maps()
