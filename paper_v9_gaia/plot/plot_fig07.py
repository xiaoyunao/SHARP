#!/usr/bin/env python3
"""Plot the orbital projections for the SHARP first-year sample.

Run in a directory with fig07_objects_orbits_revisits.csv.gz, or supply
an input path and an output PDF. Requires matplotlib >= 3.5 and numpy.
Data and marker definitions from xiaoyunao/SHARP at
c75eb3c6b09801fa7fe48d269e38d8f50e59e3ef, paper_revision_20261115
under figure_data/ and scripts/make_figures.py.
"""
import argparse
import csv
import gzip
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

STYLES = {
    # Input orbit class, marker, color, alpha, area in pt^2
    "Main belt": ("o", "#17becf", .18, 5),
    "Outer belt / Hilda": ("s", "#f58518", .70, 12),
    "Jupiter Trojan region": ("D", "#54a24b", .72, 12),
    "Inner belt / Hungaria": ("^", "#b279a2", .72, 14),
    "Mars-crosser": ("v", "#e45756", .78, 14),
    "NEO (q < 1.3 AU)": ("*", "#ff9da6", .90, 25),
    "Distant (a ≥ 5.4 au)": ("P", "#d62728", .88, 24),
}
LEGEND = {
    "NEO (q < 1.3 AU)": r"NEO ($q < 1.3$ au)",
    "Distant (a ≥ 5.4 au)": r"Distant ($a \geq 5.4$ au)",
}


def load_data(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == len({r["object_key"] for r in rows})
    with open("../tables/after_regions.csv") as src:
        regions = {r["orbit_class"]: r for r in csv.DictReader(src)}
    assert sum(int(r["detections"]) for r in rows)==sum(int(r["Pos"]) for r in regions.values())
    assert len(rows)==sum(int(r["N"]) for r in regions.values())
    assert all(sum(r["orbit_class"]==k for r in rows)==int(regions[k]["N"]) for k in STYLES)
    assert {r["orbit_class"] for r in rows} == set(STYLES)
    data = np.array([[r[k] for k in ("a_au", "ecc", "inc_deg")] for r in rows], dtype=float)
    assert np.isfinite(data).all() and np.all(data[:, [0, 2]] > 0)
    classes = np.array([r["orbit_class"] for r in rows])
    nights = np.array([int(r["nights"]) for r in rows])
    span = np.array([float(r["span_days"]) for r in rows])
    counts = np.array([int(r["detections"]) for r in rows])
    for n in (2, 5, 10):
        print(f"Objects observed on >= {n} nights: {sum(nights >= n)}")
    print(f"Median span of multi-night objects: {np.median(span[nights > 1]):.4f} d")
    print(f"Objects with >= 30 detections: {sum(counts >= 30)}")
    print(f"Objects spanning >= 30 d: {sum(span >= 30)}")
    return data, classes


def plot(path, output):
    data, classes = load_data(path)
    mpl.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
        "font.size": 12, "axes.labelsize": 14, "axes.titlesize": 13.5,
        "mathtext.fontset": "stix", "pdf.fonttype": 42, "ps.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": .9, "legend.frameon": False,
        "xtick.direction": "out", "ytick.direction": "out",
    })
    # Fixed physical dimensions for equal square plotting areas in the PDF.
    w, h, side = 8.45, 4.39, 3.48
    fig = plt.figure(figsize=(w, h))
    a, b = [fig.add_axes([left/w, .56/h, side/w, side/h]) for left in (.58, 4.86)]
    handles = []
    for label, (marker, color, alpha, size) in STYLES.items():
        x, e, i = data[classes == label].T
        assert len(x)>0, label
        for ax, y in ((a, e), (b, i)):
            ax.scatter(x, y, s=size, color=color, marker=marker, alpha=alpha,
                       linewidths=0, rasterized=True)
        handles.append(Line2D([], [], marker=marker, linestyle="none", markeredgewidth=0,
                              color=color, label=LEGEND.get(label, label), markersize=7.5))
    curve = np.geomspace(1.3, data[:, 0].max(), 300)
    a.plot(curve, 1-1.3/curve, linewidth=1, linestyle="--", color="#64737e")
    a.text(17, .858, r"$q = 1.3$ au", fontsize=11.5, color="#364750", rotation=7)
    a.set_ylabel("Eccentricity")
    b.set(yscale="log", ylabel="Inclination [deg]")
    b.legend(handles=handles, loc="lower right", fontsize=10, handlelength=1.2,
             borderaxespad=.32, handletextpad=.46, labelspacing=.26)
    for ax, title in ((a, "(a) Semimajor axis and eccentricity"),
                      (b, "(b) Semimajor axis and inclination")):
        ax.set(xscale="log", xlabel="Semimajor axis [au]")
        ax.set_title(title, loc="left", pad=6)
        ax.set_axisbelow(True)
        ax.grid(True, axis="y", alpha=.18, linewidth=.55)
        ax.set_box_aspect(1)
    fig.canvas.draw()
    for ax in (a, b):
        assert np.isclose(ax.bbox.width, ax.bbox.height)
        assert sum(len(sc.get_offsets()) for sc in ax.collections) == len(data)
    fig.savefig(output, dpi=450, bbox_inches="tight", pad_inches=.06,
                metadata={"Title": "SHARP first-year asteroid orbital distributions"})
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", nargs="?", type=Path, default=Path("fig07_objects_orbits_revisits.csv.gz"))
    p.add_argument("output", nargs="?", type=Path, default=Path("fig07_orbits_and_revisits.pdf"))
    args = p.parse_args()
    plot(args.input, args.output)
