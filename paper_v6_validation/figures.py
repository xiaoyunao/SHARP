from sample import *
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt
import sys

o = Path(sys.argv[1])
d = o / "figures"
d.mkdir(exist_ok=True)
blue, orange, green, ink = "#24658a", "#bf5b25", "#287460", "#1f2930"
plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["Liberation Serif", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 10,
        "axes.labelsize": 11,
        "legend.fontsize": 9,
        "axes.edgecolor": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "legend.frameon": False,
        "lines.markersize": 4,
    }
)


def save(f, n):
    for ext in ["png", "pdf"]:
        f.savefig(d / (n + "." + ext), dpi=280, bbox_inches="tight", pad_inches=0.045)
    plt.close(f)


def table(n):
    return pd.read_csv(o / (n + ".csv"))


f, ax = plt.subplots(figsize=(4.3, 3.35))
a = pd.read_csv(A / "figure_data/fig05_photometry_vs_mag.csv").query(
    "metric=='magerr_aper4'"
)
x = a.g_aper_low + 0.25
ax.fill_between(x, a.p16, a.p84, color=blue, alpha=0.12, lw=0)
ax.plot(x, a["median"], color=blue, label="Asteroids, formal (16–84%)")
b = table("precision").query("cls=='same' and comparable>=30")
ax.plot(b.W, b.formal, "--", color=green, label="Stars, formal")
ax.fill_between(b.W, b.lo, b.hi, color=orange, alpha=0.17, lw=0)
ax.plot(b.W, b.single, "o-", color=orange, label="Stars, repeatability (95% CI)")
ax.set(
    yscale="log",
    xlabel=r"$W$ or stellar $W_{\rm ref}$ [mag]",
    ylabel="Single-measurement error [mag]",
    xlim=(11, 21),
    ylim=(0.0007, 0.55),
)
ax.legend()
save(f, "fig5b")
f, (ax, bx) = plt.subplots(1, 2, figsize=(7.6, 3.15), layout="constrained")
for k, lab, col in zip(
    ["same", "night", "field", "both"],
    ["Same field and night", "Different night", "Different field", "Both different"],
    [blue, green, orange, ink],
):
    b = table("precision").query("cls==@k and stars>=25")
    ax.plot(b.W, b.half68, ".-", color=col, label=lab)
    c = table("offsets").query("cls==@k").iloc[0]
    j = ["same", "night", "field", "both"].index(k)
    bx.plot([j, j], [c.med_lo, c.med_hi], lw=2, color=col)
    bx.scatter(j, c.common_median, c=col, s=27)
    bx.scatter(j, c.common_p90, marker="D", edgecolor=col, facecolor="white")
ax.set(
    xlabel=r"$W_{\rm ref}$ [mag]",
    ylabel=r"68% half-width of $\Delta W$ [mag]",
    yscale="log",
    ylim=(0.008, 0.9),
)
ax.legend(fontsize=8)
bx.set(
    xticks=range(4),
    xticklabels=["Same", "Night", "Field", "Both"],
    ylabel="Absolute common shift [mag]",
    xlabel="Coordinate changed",
    xlim=(-0.5, 3.5),
    ylim=(0, None),
)
bx.plot([], [], "o", c=ink, label="Median (95% CI)")
bx.plot([], [], "D", mfc="white", c=ink, label="90th percentile")
bx.legend(loc="upper left", fontsize=8)
save(f, "offsets")
f, (ax, bx) = plt.subplots(1, 2, figsize=(7.3, 3.2), sharey=True, layout="constrained")
a = table("apertures").query("status=='ok'")
for k, axis, label in zip(
    ["seeing_arcsec", "sky_adu"], [ax, bx], ["FWHM [arcsec]", "Sky [ADU per pixel]"]
):
    axis.scatter(a[k], a.limit, s=9, alpha=0.47, color=blue, edgecolor="none")
    q = a.groupby(pd.qcut(a[k], 6, duplicates="drop"), observed=True)[
        [k, "limit"]
    ].median()
    axis.plot(q[k], q.limit, "o-", color=orange)
    axis.set_xlabel(label)
bx.set_xscale("log")
ax.set_ylabel(r"Blank-aperture $W_5$ [mag]")
save(f, "depth")
f, axes = plt.subplots(1, 3, figsize=(7.6, 3), sharey=True, layout="constrained")
u = table("response")
obs = table("selection").query("mode=='all'").iloc[:4]
for j, amp in enumerate([0.15, 0.4, 0.75]):
    ax = axes[j]
    for h, col, dx, lab in [
        (0, blue, -0.12, "Symmetric"),
        (0.35, orange, 0.12, "Asymmetric"),
    ]:
        a = u[(u.amplitude == amp) & (u.odd == h)]
        ax.errorbar(
            a.bin + dx,
            a.fraction,
            yerr=[a.fraction - a.low, a.high - a.fraction],
            fmt="o-",
            color=col,
            capsize=2,
            label=lab,
        )
    ax.plot(range(4), obs.fraction, "s:", mfc="white", c=ink, label="Catalog sample")
    ax.set(
        xticks=range(4),
        xticklabels=["≤6", "6–12", "12–24", ">24"],
        title=f"{amp:.2f} mag",
        ylim=(-0.04, 1.04),
    )
    ax.tick_params(labelsize=8)
axes[0].set_ylabel("Accepted and matched fraction")
axes[1].set_xlabel("Rotation period [h]")
axes[0].legend(fontsize=8)
save(f, "cadence")
u = table("profiles").query("kind=='archive' and width=='normal' and psf=='normal'")
if len(u):
    r = u.sort_values("linear_arcsec", ascending=False).iloc[0]
    p = table("positions")
    p = p[p.member_hash == r.member_hash]
    f, axes = plt.subplots(1, 2, figsize=(7.3, 3.2), layout="constrained")
    for k, ax, lab in zip(["E", "N"], axes, ["East", "North"]):
        for key, col, mark, title in [
            ("linear", orange, "s--", "Uniform motion"),
            ("pointing", blue, "o-", "Pointing"),
        ]:
            ax.plot(p.minutes, p[key + "_" + k], mark, c=col, lw=1.3, label=title)
        ax.plot(p.minutes, p[lab.lower()], "x", c=ink, ms=7, mew=1.5, label="Held out")
        ax.set(xlabel="Elapsed time [min]", ylabel=lab + " offset [arcsec]")
    axes[0].legend(fontsize=8)
    f.suptitle(str(pd.to_datetime(str(r.night)).date()), fontsize=11)
    save(f, "reflection")
