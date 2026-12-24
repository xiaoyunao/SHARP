"""All plots from compact tables. Run from analysis root."""

from pathlib import Path
import numpy as np, pandas as pd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import sys

blue = "#176596"
red = "#b14232"
green = "#1b8064"
dark = "#233143"
gold = "#d08021"
mpl.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": dark,
        "axes.labelcolor": dark,
        "text.color": dark,
        "axes.titleweight": "semibold",
        "axes.titlelocation": "left",
        "axes.titlesize": 11,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.alpha": 0.15,
        "legend.frameon": False,
        "legend.fontsize": 9,
        "pdf.fonttype": 42,
        "axes.labelsize": 10,
        "axes.formatter.useoffset": False,
    }
)
Path("figures").mkdir(exist_ok=True)


def read(key):
    f = Path("tables") / (key + ".csv")
    return pd.read_csv(f if f.exists() else str(f) + ".gz", low_memory=False)


def save(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig("figures/" + name + "." + ext, dpi=185, bbox_inches="tight", pad_inches=0.09)
    plt.close(fig)


def maps():
    a = read("detector")
    fig, ax = plt.subplots(
        2, 2, figsize=(8.4, 7.6), layout="constrained", sharex=True, sharey=True
    )
    for p, key, title in zip(
        ax.flat,
        ["native", "after", "growth", "large"],
        ["Native W₈ − reference", "Corrected W₈ − reference", "W₈ − W₁₈", "W₁₈ − reference"],
    ):
        q = a.pivot(index="ybin", columns="xbin", values=key).reindex(
            index=range(16), columns=range(16)
        )
        p.grid(False)
        im = p.imshow(
            q * 1000,
            extent=(0, 9216, 0, 9232),
            origin="lower",
            cmap="RdBu_r",
            vmin=-100,
            vmax=100,
        )
        p.set_title(title)
        for x in range(1152, 9216, 1152):
            p.axvline(x, lw=0.5, c="k", alpha=0.25)
        p.axhline(4616, lw=0.6, c="k", alpha=0.35)
        p.set_xticks([0, 3000, 6000, 9000])
        p.set_yticks([0, 3000, 6000, 9000])
    fig.colorbar(
        im,
        ax=ax.ravel().tolist(),
        shrink=0.72,
        label="Exposure-centered median (mmag)",
        extend="both",
    )
    fig.supxlabel("Detector x (pixel)", fontsize=11)
    fig.supylabel("Detector y (pixel)", fontsize=11)
    save(fig, "response")
    fig, ax = plt.subplots(2, 2, figsize=(10, 6.5), layout="constrained")
    for p, k in zip(ax[0], ["x", "y"]):
        q = a.groupby(k + "bin").median()
        for j, c, label in [
            ("d6", red, 6),
            ("native", gold, 8),
            ("d10", green, 10),
            ("large", blue, 18),
            ("wide", dark, 30),
        ]:
            p.plot(
                (q.index + 0.5) * (576 if k == "x" else 577),
                q[j] * 1e3,
                "o-",
                ms=3,
                lw=1.5,
                label=str(label),
                color=c,
            )
        p.set(xlabel=f"Detector {k} (pixel)", ylabel="Median residual (mmag)")
        p.set_title("Aperture diameter (pixel)" if k == "x" else "Orthogonal profile")
        if k == "x":
            p.legend(ncol=5, loc="upper center", columnspacing=0.65, handlelength=1)
        p.margins(y=0.24)
    for p, flag, label in zip(ax[1], [False, True], ["Seven vertical seams", "Bank boundary"]):
        s = read("seams")
        t = s[(s.seam == 8) == flag].groupby("bin").median()
        for j, c, h in [
            ("native", red, "Native"),
            ("after", blue, "Corrected"),
            ("growth", green, "Growth"),
        ]:
            p.plot((t.index + 0.5) * 20, 1e3 * t[j], "o-", ms=3, c=c, label=h)
        p.axvline(0, c=dark, ls=":", lw=1)
        p.set(xlabel="Signed distance (pixel)", ylabel="Residual (mmag)")
        p.set_title(label)
        p.margins(y=0.23)
    ax[1, 0].legend(ncol=3, loc="upper center", columnspacing=1, handlelength=1)
    save(fig, "growth")


def depth():
    a = read("bias")
    b = read("recovery")
    f = read("depth_frames")
    fig, ax = plt.subplots(2, 2, figsize=(10.3, 6.8), layout="constrained")
    p = ax[0, 0]
    for k, c, name in [
        ("clip", red, "Clipped mean"),
        ("masked", gold, "Masked mean"),
        ("robust", blue, "Masked median"),
    ]:
        v = a[(a.sky == k) & (a["mask"] < 5)]
        p.plot(v["mask"], v.signed * 100, "o-", c=c, label=name)
    p.axhline(0, lw=0.8, c=dark)
    p.set_xticks(range(5), ["All", "L2", "Gaia", "Both", "L2 × 2"])
    p.set(xlabel="Core mask", ylabel="Blank median / 5σ flux (%)")
    p.set_title("Sky estimator and source masks")
    p.legend(loc="lower left", fontsize=8, ncol=1)
    p.set_ylim(min(-6, p.get_ylim()[0]), 1.5)
    x = np.nan_to_num(10 ** (-0.4 * b.delta))
    p = ax[0, 1]
    p.plot([0, 2.6], [0, 13], ls="--", c=dark, label="Background-only scaling")
    p.errorbar(
        x,
        b.sn,
        yerr=[b.sn - b.lo, b.hi - b.sn],
        fmt="o",
        capsize=4,
        c=blue,
        ms=5,
        label="Image injections",
    )
    p.axhline(5, ls=":", color=red)
    p.axvline(1, ls=":", color=red)
    p.set(xlabel="Input flux / predicted 5σ flux", ylabel="Recovered signal / scatter")
    p.set_title("Forced photometry")
    p.legend()
    p = ax[1, 0]
    p.plot(x, b.detect * 100, "o-", c=green)
    p.axvline(1, ls=":", c=red)
    p.set(xlabel="Input flux / predicted 5σ flux", ylabel="Blind matches (%)", ylim=(-3, 103))
    p.set_title("Blind extraction within 2 pixels")
    p = ax[1, 1]
    for key, c, label in [("native", red, "Native"), ("corrected", blue, "Corrected")]:
        q = f[f.channels >= 12].sort_values(key)
        p.step(
            q[key],
            100 * q.weight.cumsum() / q.weight.sum(),
            where="post",
            lw=1.8,
            c=c,
            label=label,
        )
    p.axvline(18.8654, ls=":", c=dark, label="Previous median")
    p.set(xlabel="30 s point-source depth (W mag)", ylabel="Weighted cumulative fraction (%)")
    p.set_title("Supported visits")
    p.legend(loc="upper left")
    save(fig, "depth")


def fold(p, b, colors, title):
    for n, d in b.groupby("night"):
        p.errorbar(
            d.phase,
            d.y,
            yerr=d.error,
            fmt="o",
            ms=4,
            mew=0.4,
            mec=dark,
            color=colors[n],
            ecolor=mpl.colors.to_rgba(colors[n], 0.55),
            lw=0.9,
        )
    c = np.arange(0, 1.001, 0.002)

    def harmonic(x):
        return np.array(
            [
                np.cos(j * 2 * np.pi * x) if func == 0 else np.sin(j * 2 * np.pi * x)
                for j in [1, 2]
                for func in [0, 1]
            ]
        ).T

    p.plot(
        c,
        harmonic(c) @ np.linalg.lstsq(harmonic(b.phase.values), b.curve, rcond=None)[0],
        lw=1.8,
        c="#15191c",
    )
    p.set(xlim=(0, 1), xticks=[0, 0.25, 0.5, 0.75, 1], xlabel="Phase", ylabel="ΔW (mag)")
    p.set_title(title + "    %.6f h" % b.h.iloc[0])
    p.invert_yaxis()


def periods():
    a = read("epochs")
    z = read("lightcurves").merge(
        a[["eid", "number", "night", "field", "emit"]], on=["number", "eid"], validate="m:1"
    )
    for k in [92554, 197072]:
        d = a[a.number == k].sort_values("emit")
        nights = sorted(d.night.unique())
        colors = {
            n: mpl.colormaps["turbo"]((j + 0.35) / (len(nights) + 0.2))
            for j, n in enumerate(nights)
        }
        fig, ax = plt.subplots(
            4, 2, figsize=(11, 12.5), layout="constrained", height_ratios=[1.25, 0.95, 0.9, 1]
        )
        q = z[(z.number == k) & (z["mode"] == "F")]
        for p, key in zip(ax[0], ["short", "long"]):
            fold(p, q[q.peak == key], colors, "Short" if key == "short" else "Long")
        v = read("profiles")
        v = v[v.number == k]
        T = np.ptp(d.emit)
        for p, h in zip(ax[1], sorted(v.seed.unique())):
            for m, c in [("A", red), ("C", gold), ("F", blue)]:
                t = v[(v.seed == h) & (v["mode"] == m)]
                p.plot((t.f - 24 / h) * T, t.chi - t.chi.min(), c=c, lw=1.4, label=m)
            p.set(xlabel="Offset from seed (1/T)", ylabel="Local Δχ²")
            p.set_title("Profile at %.5f h" % h)
            p.legend(ncol=3, loc="upper center")
            p.margins(y=0.23)
        w = read("window")
        p = ax[2, 0]
        for m, key, c, L in [
            ("A", "raw", dark, "Raw"),
            ("A", "projected", red, "Night"),
            ("D1", "projected", blue, "Field-night"),
        ]:
            t = w[(w.number == k) & (w["mode"] == m)]
            off = t[t.tag == "difference"].offset.iloc[0]
            t = t[abs(t.offset - off) < 1.25].sort_values("offset")
            p.plot(t.offset, t[key], lw=1.5, c=c, label=L)
        p.axvline(off, c=dark, ls=":", lw=1)
        p.set(xlabel="Frequency offset (cycles/day)", ylabel="Window modulus", ylim=(-0.02, 1.16))
        p.set_title("Long-frequency response")
        p.legend(ncol=3, loc="upper center")
        p = ax[2, 1]
        t = d.reset_index(drop=True)
        for j, (n, u) in enumerate(t.groupby("night")):
            p.plot(u.index, u.correction * 1e3, "-", lw=1, color=colors[n])
            for f, r in u.groupby("field"):
                p.scatter(
                    r.index,
                    r.correction * 1e3,
                    marker=["o", "^", "s", "D", "v", "P"][sorted(t.field.unique()).index(f)],
                    s=29,
                    c=[colors[n]],
                    edgecolor=dark,
                    lw=0.45,
                )
        p.set(xlabel="Measurement in time order", ylabel="Added to W (mmag)")
        p.set_title("Marker shape identifies field")
        p.legend(
            handles=[
                Line2D([], [], ls="", marker=h, c=dark, label=str(f))
                for f, h in zip(sorted(t.field.unique()), "o^sDvP")
            ],
            ncol=3,
            loc="best",
            columnspacing=0.7,
            handlelength=1,
            fontsize=8,
        )
        for p, name, m in zip(ax[3], ["native_omit", "rerun_omit"], ["A", "F"]):
            v = read(name)
            b = v[(v.number == k) & (v["mode"] == m)].sort_values("night")
            p.axhline(0, c=dark, lw=0.8)
            p.bar(
                range(len(nights)),
                b.short_minus_long,
                color=[colors[n] for n in nights],
                width=0.8,
            )
            p.set_xticks(
                range(len(nights)),
                [str(n)[4:6] + "/" + str(n)[6:] for n in nights],
                rotation=55,
                fontsize=8,
            )
            p.set(xlabel="Omitted night (month/day)", ylabel="BIC short − long")
            p.set_title(m + "   Positive favors long")
        fig.suptitle(
            f"({k})   "
            + ("2000 OK38" if k == 92554 else "2003 UJ167")
            + "    /    Stellar correction and residual covariance (F)",
            fontsize=14,
        )
        save(fig, str(k))
    fig, ax = plt.subplots(7, 2, figsize=(9.3, 16), layout="constrained")
    for row, k in zip(ax, sorted(a.number.unique())):
        t = z[(z.number == k) & (z.peak == "best")]
        nights = sorted(t.night.unique())
        colors = {
            n: mpl.colormaps["turbo"]((j + 0.35) / (len(nights) + 0.2))
            for j, n in enumerate(nights)
        }
        for p, m in zip(row, ["A", "F"]):
            fold(
                p, t[t["mode"] == m], colors, f"({k})  " + ("Native" if m == "A" else "Corrected")
            )
            p.yaxis.set_major_locator(MaxNLocator(4))
            if p not in ax[-1]:
                p.set_xlabel("")
    save(fig, "seven")


if __name__ == "__main__":
    maps()
    depth()
    if len(sys.argv) == 1:
        periods()
