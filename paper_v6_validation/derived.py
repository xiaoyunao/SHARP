"""Produce a compact report directly from the new snapshot."""

import sys
from pathlib import Path
import pandas as pd, numpy as np

o = Path(sys.argv[1])


def read(n):
    return pd.read_csv(o / (n + ".csv"))


l = pd.read_csv(o / "ledger.csv.gz", low_memory=False)
m = l.dropna(subset=["detected"])
d = read("offsets").set_index("cls")
e = read("errors").iloc[0]
h = read("precision").query("cls=='same' and W in [14.25,16.25,18.25]")
b = read("parent").set_index("W")
s = pd.read_csv(o / "fits.csv.gz").query("mode=='empirical'")
sel = s[s.selected]
u = read("response")
with open(o / "model.md", "w") as f:

    def line(v=""):
        print(v, file=f)

    line("# Stellar precision and period sensitivity")
    line()
    line(
        f"**Treat changes of field as a possible photometric step.** This snapshot covers {len(m):,} of 53,398 catalogs on {m.night_id.nunique()} nights. It samples sky cells within each exposure. Native offsets are differences of matched stars at 13 ≤ Wref ≤ 17.5. Quoted intervals use night and field weights. The common shift is the absolute median difference per exposure pair, then summarized across pairs. It includes estimation noise."
    )
    line()
    line(
        "| Endpoints | Stars | Nights | Pairs with ≥8 stars | Median shift [mag] (95% interval) | 90th percentile [mag] |"
    )
    line("|---|---:|---:|---:|---:|---:|")
    for k, lab in [
        ("same", "Same night and field"),
        ("night", "Night changes"),
        ("field", "Field changes"),
        ("both", "Both change"),
    ]:
        r = d.loc[k]
        line(
            f"|{lab}|{r.stars:,.0f}|{r.nights:.0f}|{r.edges:,.0f}|{r.common_median:.4f} ({r.med_lo:.4f}–{r.med_hi:.4f})|{r.common_p90:.4f}|"
        )
    line()
    line(
        "Within one night and field, comparable-error pairs give the following conditional estimates. Requiring two usable detections limits the faint end. Parent fractions include quality, color and isolation effects."
    )
    line()
    line(
        "| Wref bin center | Stellar single [mag] (95% interval) | Formal [mag] | Usable parent fraction |"
    )
    line("|---|---:|---:|---:|")
    for r in h.itertuples():
        line(
            f'|{r.W:.2f}|{r.single:.4f} ({r.lo:.4f}–{r.hi:.4f})|{r.formal:.4f}|{b.loc[r.W,"fraction"]:.1%}|'
        )
    line()
    line(
        f"For sensitivity tests at 13–18.5 mag, combine {e.scale:.3f} times the native error, {e.floor:.4f} mag independent floor and {e.exposure:.4f} mag per exposure in quadrature. Add {e.field:.4f} mag as a shared random offset per field within a night, keeping a free nightly mean. The native standardized width on {int(e.test):,} held-out same-field pairs is {e.held_raw:.3f}, becoming {e.held_model:.3f}. Subgroups and overlaps require separate checks. This is a sensitivity model, not a recalibration."
    )
    line()
    line(
        f"**The alternative model selects {len(sel)}/855** including {sel.stable.sum()} of the original 86 and {sum(~sel.stable)} additions. Counts by locked reference are "
        + ", ".join(
            f"{sum(sel.outcome==k)} {k}"
            for k in ["direct", "doubled", "daily", "other", "unknown"]
        )
        + ". No reference was used in the fit. Selected counts alone do not validate the alternative weights."
    )
    line()
    old = (
        pd.read_csv(o / "fits.csv.gz")
        .query("mode=='all' and selected")
        .set_index("number")
    )
    new = s.set_index("number").loc[old.index]
    line(
        f'Among the original 86, {sum(abs(old.freq-new.freq)*old.span_d>.25)} shift by more than 0.25/T in frequency. Median local uncertainty changes from {old.sigma_h.median():.5f} to {new.sigma_h.median():.5f} h. {new.loc[[80605,104179,159781,190434,194592],"selected"].sum()} of the five still pass.'
    )
    line()
    line("## Paired cadence experiment")
    line()
    line(
        "Each entry counts accepted and matched periods per 30 real schedules with a common noise draw per schedule, changing the spin period, full amplitude or shape. The comparison tests one or two observed cycles per rotation. It cannot identify spin multiplicity. Errors and outcomes by trial are in [response.csv](response.csv) and [injections](injections.csv.gz)."
    )
    line()
    line("| Amplitude [mag] | Shape | 2.1–6 h | 6–12 h | 12–24 h | 24–60 h |")
    line("|---|---|---:|---:|---:|---:|")
    for (amp, odd), g in u[u.amplitude > 0].groupby(["amplitude", "odd"]):
        line(
            f'|{amp:.2f}|{"Asymmetric" if odd else "Symmetric"}|'
            + "|".join(map(str, g.sort_values("bin").matched))
            + "|"
        )
    line()
    line(
        f'{u.loc[u.bin==4,"selected"].sum()}/30 null trials pass. Schedules span median W 15.28–18.33, 5–21 nights, 2–9 fields and maximum intranight spans 1.40–5.20 h. The slow-period decline at fixed amplitude and noise supports a cadence and selection contribution. These simulations are conditional on the 30 schedules.'
    )
