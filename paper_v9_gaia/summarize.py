from pathlib import Path
import pandas as pd, numpy as np, sys, os, json
from parent import load
from astropy.io import fits

D = Path("tables")
style = Path("private/original/style_reference/pre_gaia")


def sampling(tag):
    c = pd.read_csv(D / f"{tag}_cohorts.csv")
    v = pd.read_csv(D / f"{tag}_visits.csv.gz")
    f = pd.read_csv(D / f"{tag}_fits.csv.gz")
    r = pd.read_csv(D / f"{tag}_references.csv")
    a = r[r.selected]
    single = c.span_choice >= 0
    three = f[f["mode"] == "three"]
    points = pd.read_parquet(f"private/{tag}_points.parquet")
    schedule = (
        pd.read_csv("base/ledger.csv.gz", usecols=["eid", "order_block"])
        .set_index("eid")
        .order_block
    )
    points["block"] = points.eid.map(schedule)
    blocks = (
        points.groupby(["number", "night_id"])
        .block.agg(blocks="nunique", order_matched="count")
        .reset_index()
        .rename(columns={"night_id": "night"})
    )
    v = v.merge(blocks, validate="1:1")
    v["cause"] = np.select(
        [
            v.fields > 1,
            v.centers > 1,
            v.blocks > 1,
            v.order_matched.eq(v.points) & v.blocks.eq(1),
        ],
        ["overlap", "offset", "second_cycle", "one_cycle"],
        "unassigned",
    )
    v.to_csv(D / f"{tag}_blocks.csv.gz", index=False)
    if tag == "before":
        old = pd.read_csv("base/visits.csv")
        assert len(
            old.merge(
                v[v.selected],
                on=["number", "night", "cause", "blocks", "order_matched"],
            )
        ) == len(old)
    later = set(v.query("selected and cause=='second_cycle' and points>3").number)
    print(
        "later all, >3",
        v.query("selected and cause=='second_cycle'").number.nunique(),
        len(later),
    )
    out = c[["number", "selected"]].assign(
        single=single, three=c.number.isin(three.number), later=c.number.isin(later)
    )
    out["qualified_single_selected"] = out.number.isin(
        f[(f["mode"] == "span_choice") & f.selected].number
    )
    out["qualified_three_selected"] = out.number.isin(three[three.selected].number)
    out.to_csv(D / f"{tag}_comparisons.csv", index=False)
    vals = dict(
        searched=len(c),
        accepted=len(a),
        singleSpan=c.single_days.median(),
        fullSpan=c.all_days.median(),
        needFields=(~single & c.selected).sum(),
        singleEligible=single.sum(),
        later=len(later),
        trimEligible=len(three),
        trimFull=a.number.isin(three.number).sum(),
        trimKept=three.selected.sum(),
        matches=a.recovered.sum(),
        withRef=a.ref_h.count(),
        refPool=r.ref_h.count(),
        amp=a.amplitude_mag.median(),
    )
    for key, mask in [
        ("fast", r.ref_h <= 12),
        ("mid", (r.ref_h > 12) & (r.ref_h <= 24)),
        ("slow", r.ref_h > 24),
    ]:
        vals[key + "N"] = mask.sum()
        vals[key + "OK"] = r[mask].recovered.sum()
    print(tag, vals)
    a.to_csv(D / f"{tag}_selected.csv", index=False)
    return vals


s = [sampling(tag) for tag in ["before", "after"]]
pd.DataFrame(s, index=["before", "after"]).T.to_csv(D / "sampling.csv")
stage = {}


def add(key, val, evidence):
    assert key not in stage
    stage[key] = (str(val), "summarize.py / " + evidence)


def word(n):
    return [
        "none",
        "one",
        "two",
        "three",
        "four",
        "five",
        "six",
        "seven",
        "eight",
        "nine",
    ][int(n)]


q = pd.read_csv(D / "after_science.csv", index_col=0).after
for (
    key
) in "positions asteroids astNights radialOC speed multi multiSpan goodPhot ocMid ocRA ocDec typNights mbFrac step trail spanDays onlyCross".split():
    x = q["multiSpan" if key == "spanDays" else key]
    val = (
        word(x)
        if key == "typNights"
        else (
            f"{x:+.2f}"
            if key in ("ocRA", "ocDec")
            else (
                f"{x:.2f}"
                if key in ("radialOC", "speed", "ocMid", "trail")
                else f"{x:.1f}" if key in ("multiSpan", "mbFrac") else f"{x:,.0f}"
            )
        )
    )
    add(
        key,
        val,
        "science.py tables/after_science.csv "
        + ("multiSpan" if key == "spanDays" else key),
    )
for key, x in s[-1].items():
    add(
        key,
        (
            f"{x:.2f}"
            if key == "amp"
            else "none" if key == "slowOK" and x == 0 else f"{x:.0f}"
        ),
        "periods.py + compare.py tables/sampling.csv after " + key,
    )
for r in pd.read_csv(D / "after_regions.csv").itertuples():
    tag = {
        "NEO": "nea",
        "Mars-crosser": "mars",
        "Inner": "inner",
        "Main": "main",
        "Outer": "outer",
        "Jupiter": "trojan",
        "Distant": "far",
    }[r.orbit_class.split()[0]]
    for key in ["N", "Pos", "Multi", "Span"]:
        x = getattr(r, key)
        add(
            tag + key,
            f"{x:.1f}" if key == "Span" else f"{x:,}",
            "science.py tables/after_regions.csv " + r.orbit_class + " " + key,
        )
d = pd.read_csv(D / "after_diagnostics.csv")
a = d.query("series=='corrected'").set_index("number")
b = d.query("series=='native'").set_index("number")
z = pd.read_csv(D / "after_night.csv")
for k, r in a.iterrows():
    prec = 4 if r.sigma_h >= 0.001 else 5

    def pm(p, e):
        return f"${p:.{prec}f}\\pm{e:.{prec}f}$"

    for key, val in dict(
        Points=int(r.points),
        Nights=int(r.nights),
        Span=f"{r.span_d:.1f}",
        Amp=f"{r.amplitude_mag:.2f}",
        Phot=pm(r.P_h, r.sigma_h),
        Spin=pm(r.long_h, r.long_err),
    ).items():
        add(
            "a" + str(k) + key,
            val,
            "compare.py tables/after_diagnostics.csv corrected "
            + str(k)
            + " "
            + dict(
                Points="points",
                Nights="nights",
                Span="span_d",
                Amp="amplitude_mag",
                Phot="P_h sigma_h",
                Spin="long_h long_err",
            )[key],
        )
assert (
    set(a.index) == set([80605, 104179, 159781, 190434, 194592])
    and not b.at[104179, "selected"]
)
for key, x in dict(
    pmin=a.P_h.min(),
    pmax=a.P_h.max(),
    oddLow=a.odd_p.min(),
    oddHigh=a.odd_p.max(),
    bicBefore=b.at[104179, "delta_bic_next"],
    bicAfter=a.at[104179, "delta_bic_next"],
).items():
    add(
        key,
        f"{x:.2f}",
        "compare.py tables/after_diagnostics.csv corrected P_h / odd_p extrema or 104179 native to corrected delta_bic_next",
    )
for key, k, col in [
    ("ezPeak", 104179, "P_h"),
    ("ezAlt", 104179, "alternative_h"),
    ("mzPeak", 159781, "P_h"),
    ("mzAlt", 159781, "alternative_h"),
    ("mzBIC", 159781, "delta_bic_next"),
    ("mzPSF", 159781, "PSF_gap"),
]:
    x = a.at[k, col]
    add(
        key,
        f"{x:.3f}" if col.endswith("_h") else f"{x:.1f}",
        "compare.py tables/after_diagnostics.csv corrected " + str(k) + " " + col,
    )
for key, val in dict(
    singleNight=(z.fields == 1).sum(),
    mixNight=word((z.fields == 2).sum()),
    objectNight=len(z),
    corrRange="%.5f" % z.range_mag[z.fields == 1].median(),
    corrCross="%.3f" % z.range_mag[z.fields == 2].median(),
    ezDates=z[(z.number == 104179) & z.night_id.isin([20260902, 20260903])].n.sum(),
).items():
    add(
        key,
        val,
        "compare.py tables/after_night.csv field count / median range_mag or Sep 2+3 n",
    )
om = pd.read_csv(D / "omissions.csv")
r = pd.read_csv(D / "after_references.csv").set_index("number")
print(
    "1557 omissions", om.query('number==1557 and sample=="after"').h.agg(["min", "max"])
)
print(
    "104179 omissions",
    om.query(
        'number==104179 and sample=="after" and series=="native" and abs(delta_T)>.25'
    ),
)
print(
    "1514 omissions", om.query('number==1514 and sample=="after" and abs(delta_T)>.25')
)
for k, prefix, mult in [(1514, "ric", 1), (1557, "roe", 2)]:
    p = b.at[k, "P_h"]
    add(
        prefix + "P",
        f"{p:.4f}",
        "compare.py tables/after_diagnostics.csv native " + str(k) + " P_h",
    )
    add(
        prefix + "Alias",
        f'{abs(24/p-mult*24/r.at[k,"ref_h"]):.4f}',
        "compare.py tables/after_references.csv "
        + str(k)
        + " frequency offset from "
        + str(mult)
        + " x reference",
    )
omitted = om.query('number==1514 and sample=="after" and removed==20260508').h.item()
add(
    "ricOmit",
    f"{omitted:.4f}",
    "compare.py tables/omissions.csv 1514 native after 20260508. The old 20260308 omission no longer exists.",
)
ctrl = pd.read_csv(D / "controls.csv").set_index("sample")
v = pd.read_csv(D / "profile_controls.csv")
con = v[(v.width != "review") & (v.psf != "review")]
for key, x in dict(
    ctrlTriples=ctrl.at["linked", "after"],
    ctrlTest=ctrl.at["test", "after"],
    ctrlObj=ctrl.at["test", "objects"],
    ctrlNights=ctrl.at["test", "nights"],
    ctrlReverse=word(ctrl.at["test", "reverse"]).capitalize(),
    ctrlTotal=len(v),
    ctrlConcl=len(con),
    ctrlReject=word(((con.width == "abnormal") | (con.psf == "abnormal")).sum()),
).items():
    add(
        key,
        x if isinstance(x, str) else f"{x:,}",
        "controls.py tables/controls.csv linked + test or tables/profile_controls.csv conclusive width and PSF",
    )
inv = pd.read_csv(
    "private/original/review_inventory.csv", dtype=str, keep_default_na=False
)
assert set(stage) == set(inv.key)
inv["post_gaia_tex"] = [stage[k][0] for k in inv.key]
inv["evidence"] = [stage[k][1] for k in inv.key]
inv["verified"] = "yes"
print("keys", len(inv), "changed", sum(inv.previous_tex != inv.post_gaia_tex))
inv.to_csv(D / "inventory.csv", index=False)
