"""Draw three cached fits per page, with no refitting or peak searches."""

import pickle
import numpy as np
import pandas as pd
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from models import waves
from sample import five

ink = "#18283F"
muted = "#4F6579"
rule = "#D8E3EB"
teal = "#007565"
red = "#AA3E24"
colors = [
    "#146CB5",
    "#D36114",
    "#12885B",
    "#9C54AF",
    "#CF4269",
    "#5F7F07",
    "#268D9C",
    "#A65936",
    "#5C5ABB",
    "#B58B00",
    "#004F64",
    "#985D82",
    "#35521F",
    "#843700",
]


def label(x, y, text, size=9, color=ink, bold=False, align="left"):
    c.setFillColor(HexColor(color))
    c.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    {"left": c.drawString, "right": c.drawRightString, "mid": c.drawCentredString}[
        align
    ](x, y, str(text))


def line(x, y, x2, y2, color=rule, w=0.7):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(w)
    c.line(x, y, x2, y2)


def dot(x, y, color, r=2):
    c.setFillColor(HexColor(color))
    c.circle(x, y, r, stroke=0, fill=1)


def page(num, series, data, idx, tier):
    d = data[data.number == num]
    cache = pickle.load(open(f"cache/{series}_{num}.pkl", "rb"))[0]
    if series == "native":
        cache["A"][1].update(details.loc[num].to_dict())
    t = d.emit.values - d.emit.min()
    labels, nights = np.unique(d.night_id, return_inverse=True)
    assert len(labels) <= len(colors)
    label(28, 566, "SHARP    /    FIRST YEAR      +      PERIOD REVIEW", 9, teal, True)
    label(810, 566, f"{idx:02d}    /    09", 9, muted, True, "right")
    label(28, 539, f"({num})  {d.asteroid_name.iloc[0]}", 20, ink, True)
    label(
        810,
        541,
        f"{tier}   /   {len(d)} points   /   {len(labels)} nights   /   {np.ptp(t):.2f} days",
        11,
        muted,
        False,
        "right",
    )
    for j, x in enumerate(labels):
        dx = 32 + 56 * j
        dot(dx, 518, colors[j], 2.7)
        label(dx + 6, 515, str(x)[2:4] + "-" + str(x)[4:6] + "-" + str(x)[6:], 8)
    line(28, 504, 814, 504)
    label(28, 487, "MODEL  /  BRIGHTNESS CYCLE", 8, muted, True)
    label(290, 487, "FOLD AT P", 9, muted, True, "mid")
    label(501, 487, "FOLD AT 2P", 9, muted, True, "mid")
    label(620, 487, "COMPETING FITS", 8, muted, True)
    label(812, 487, "BIC GAP", 8, muted, True, "right")
    rows = []
    for m, (q, r) in cache.items():
        y = q.res + waves(t, q.f) @ q.beta[-4:]
        rows.append((m, q, r, y))
    lim = np.ceil(max(np.max(abs(y) + d.err.values) for m, q, r, y in rows) * 10) / 10
    for j, (m, q, r, y) in enumerate(rows):
        base = 367 - 131 * j
        title = {
            "A": "Night offsets",
            "B": "Fixed G = 0.15",
            "C": f"Fitted G = {q.g:.3f}" if m == "C" else "",
        }[m]
        label(28, base + 91, m + "   " + title, 10, ink, True)
        label(28, base + 71, f"{r['P_h']:.6f} h", 13, ink, True)
        label(28, base + 57, f"Local error   {r['sigma_h']*3600:.2f} s", 8, muted)
        label(
            28,
            base + 41,
            (
                f"F4 near 2P   {r['double_h']:.5f} h"
                if np.isfinite(r.get("double_h", np.nan))
                else "F4 unavailable"
            ),
            8,
            muted,
        )
        label(
            28,
            base + 25,
            "PASS" if r["common"] else "HOLD",
            9,
            teal if r["common"] else red,
            True,
        )
        fail = (
            r["fail"]
            .replace("blind_family", "omit")
            .replace("plus_day", "day+")
            .replace("minus_day", "day-")
            .replace("|", " / ")
        )
        label(28, base + 11, fail if not r["common"] else "All common checks", 8, muted)
        for a, x0 in enumerate([196, 407]):
            width = 186
            h = 97

            def v(z):
                return base + h * (0.5 - z / (2 * lim))

            for val in [-lim, 0, lim]:
                line(x0, v(val), x0 + width, v(val))
                if not a:
                    label(x0 - 6, v(val) - 3, f"{val:.1f}", 8, muted, False, "right")
            for tick in [0, 0.5, 1]:
                line(x0 + width * tick, base, x0 + width * tick, base + h)
                label(x0 + width * tick, base - 11, str(tick), 8, muted, False, "mid")
            for ph, z, e, l in zip((t * q.f / (a + 1)) % 1, y, d.err, nights):
                x = x0 + width * ph
                line(x, v(z - e), x, v(z + e), colors[l], 0.68)
                dot(x, v(z), colors[l], 1.9)
            xx = np.linspace(0, 1, 321)
            yy = waves(xx, 1 + a) @ q.beta[-4:]
            path = c.beginPath()
            path.moveTo(x0, v(yy[0]))
            for x, z in zip(xx[1:], yy[1:]):
                path.lineTo(x0 + width * x, v(z))
            c.setLineWidth(1.4)
            c.setStrokeColor(HexColor(ink))
            if a:
                c.setDash([3, 1.6])
            c.drawPath(path)
            c.setDash([])
        # Show discrete local competitors only. Cap the drawn length, retain values.
        for i, (tag, k, delta) in enumerate(
            [
                ("Rival", "alternative", "delta_bic_next"),
                ("2f", "half", "half_delta"),
                ("f - 1", "minus_day", "minus_day_delta"),
                ("f + 1", "plus_day", "plus_day_delta"),
                ("F4", "double", "double_delta"),
            ]
        ):
            yy = base + 86 - i * 19
            gap = r.get(delta, np.nan)
            label(620, yy, tag, 8, muted)
            if not np.isfinite(gap):
                label(811, yy, "unavailable", 8, muted, False, "right")
                continue
            label(697, yy, f"{r[k+'_h']:.4f} h", 8, ink, False, "right")
            line(706, yy + 3, 767, yy + 3)
            line(706 + 61 / 3, yy, 706 + 61 / 3, yy + 6, muted)
            color = teal if gap >= 10 else red
            dot(706 + 61 * np.clip(gap / 30, 0, 1), yy + 3, color)
            label(812, yy, f"{gap:.1f}", 8, color, True, "right")
        line(28, base - 20, 814, base - 20)
    label(
        28,
        65,
        "Phase runs from 0 to 1. Relative W magnitude increases downwards. Colors identify physical observing nights. Bars show effective errors.",
        9,
    )
    label(
        28,
        49,
        "The dashed trace repeats the brightness model twice. F4 is the separately refined four-harmonic fit near 2P. Neither curve establishes a unique spin.",
        9,
    )
    label(
        28,
        33,
        "Dots show BIC gaps on a 0 to 30 scale with a tick at 10. Values are uncapped. The rival is the best separate peak. Frequencies are in cycles per day.",
        9,
        muted,
    )
    c.showPage()


if __name__ == "__main__":
    c = Canvas("diagnostic.pdf", pagesize=(842, 595), pageCompression=1, invariant=1)
    c.setTitle("SHARP | Nine asteroid period comparisons")
    ill = pd.read_parquet("illustrated.parquet")
    native = pd.read_parquet("native.parquet")
    for j, k in enumerate(five, 1):
        page(k, "illustrated", ill, j, "Spatially corrected")
    details = pd.read_csv("model_results.csv").query("model=='A'").set_index("number")
    a = pd.read_csv("candidates.csv")
    for j, r in enumerate(a[a.tier.isin(["priority", "single_model"])].itertuples(), 6):
        page(
            r.number,
            "native",
            native,
            j,
            "Native  /  " + ("priority" if r.tier == "priority" else "C only"),
        )
    assert j == 9
    c.save()
