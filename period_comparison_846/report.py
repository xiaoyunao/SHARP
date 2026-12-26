"""Unmask only after acceptance flags are locked."""

from pathlib import Path
import pickle
import numpy as np
import pandas as pd
from lock import sha
from models import waves, error, NS
import period_core as pc
from sample import five

sources = "survey2026 damit_h partial2026 lcdb_spinaxis lcdb_summary sbdb_period_h tess2025 ztf_tess2024 lcdb_details lcdb_ambiguous".split()


def status(r):
    if pd.notna(r.ref_h):
        return "adopted"
    if any(pd.notna(r[k]) for k in sources) or str(r.mp3c) not in (
        "unlisted",
        "unchecked",
        "unverified",
        "nan",
    ):
        return "entry_without_adoption"
    return "empty_checked_fields" if r.mp3c == "unlisted" else "incomplete_coverage"


def distance(p, a, T):
    f, b = 24 / p, 24 / a
    delta = abs(f - b) * T
    label = (
        "same"
        if delta <= 0.25
        else (
            "daily"
            if abs(abs(f - b) - 1) * T <= 0.25
            else (
                "harmonic"
                if min(abs(f - b * 2), abs(f - b / 2)) * T <= 0.25
                else "different"
            )
        )
    )
    return (p - a) * 3600, p / a - 1, delta, label


def inspect(d, q):
    # Descriptive confounding checks. No field model or changes to the selection.
    w = 1 / d.err.to_numpy() ** 2
    x = waves((d.emit - d.emit.min()).to_numpy(), q.f) @ q.beta[-4:]
    x -= np.average(x, weights=w)
    tr = pd.DataFrame(
        dict(n=d.night_id, f=d.field_id, res=q.res * w, w=w, s=x * w, v=x * x * w)
    )
    g = tr.groupby("f").sum()
    share = (g.s**2 / g.w).sum() / tr.v.sum()
    repeat = g[tr.groupby("f").size() >= 3]
    offsets = repeat.res / repeat.w
    night = tr.groupby("n").v.sum() / tr.v.sum()
    return dict(
        field_share=share,
        residual_span=np.ptp(offsets) if len(offsets) else np.nan,
        repeated_fields=len(offsets),
        top_night=int(night.idxmax()),
        night_share=night.max(),
    )


def local_a(d, q):
    """Only missing A local diagnostics on the new common-cut shortlist."""
    t = d.emit.values - d.emit.min()
    args = (t, d.mag_aper4.values, d.err.values, d.night_id.values)
    rows = {}
    for name, x, o in [
        ("base", q.f, 2),
        ("half", q.f * 2, 2),
        ("plus_day", q.f + 1, 2),
        ("minus_day", q.f - 1, 2),
        ("double", q.f / 2, 4),
    ]:
        if x <= 0:
            continue
        h, _ = pc.refine(*args, x, 0.15 / np.ptp(t), o)
        if h is None:
            continue
        rows[name + "_h"] = 24 / h.frequency
        rows[name + "_bic"] = h.bic
        rows[name + "_gap"] = pc.phase_gap(t, h.frequency)
        if name != "base":
            rows[name + "_delta"] = h.bic - rows["base_bic"]
        if o == 4:
            rows["long_err"] = error(
                d, t, NS(f=h.frequency, k=4, beta=h.coefficients, chi=h.chi2), "A"
            )
    return rows


def make():
    assert Path("blind.sha256").read_text().split()[0] == sha("blind.csv")
    df = pd.read_csv("blind.csv").rename(
        columns={
            "blind_blind_rms": "blind_rms",
            "absolute_absolute_rms": "absolute_rms",
        }
    )
    df = df.drop(columns=["mode", "selected", "scaled_gap", "odd_positive_fraction"])
    df["chi2_red"] = df.chi2 / (
        df.points
        - np.where(df.model == "A", df.nights + 5, np.where(df.model == "B", 6, 7))
    )
    df["diagnostics"] = np.where(
        df.loo_family.notna(), "blind complete", "screened out before blind"
    )
    df["phase_max_deg"] = df.phase_min_deg + df.phase_span_deg
    assert len(df) == 2553 and not df.duplicated(["number", "model", "series"]).any()
    ref = pd.read_csv("inputs/after_references.csv")
    ref["reference_status"] = ref.apply(status, axis=1)
    a = ref.set_index("number")
    for _, r in ref.iterrows():
        first = next(
            (
                (k, float(v))
                for k in sources
                for v in str(r[k]).split("|")
                if v not in ("nan", "entry", "") and float(v) > 0
            ),
            ("none", np.nan),
        )
        assert first[0] == r.ref_source and np.isclose(
            first[1], r.ref_h, equal_nan=True
        )
    df = df.merge(
        ref[
            [
                "number",
                "ref_h",
                "ref_source",
                "reference_status",
                "mp3c",
                "LCDB_U",
                *sources,
            ]
        ],
        on="number",
        validate="m:1",
    )
    df["match"] = np.select(
        [
            df.ref_h.isna(),
            abs(df.P_h / df.ref_h - 1) <= 0.01,
            abs(2 * df.P_h / df.ref_h - 1) <= 0.01,
        ],
        ["no_reference", "direct", "doubled"],
        "disagree",
    )
    df["recovered"] = df.common & df.match.isin(["direct", "doubled"])
    df["predictive"] = df.predictive.eq(True).where(df.model != "A")
    df["exploratory"] = df.exploratory.eq(True).where(df.model != "A")
    allrows = df.set_index(["series", "number", "model"])
    pop = df[df.series == "native"].copy()
    abc = {k: pop[pop.model == k].set_index("number").sort_index() for k in "ABC"}
    A, B, C = abc.values()
    assert (A.common == a.selected.sort_index()).all()
    np.testing.assert_allclose(A.P_h, a.P_h.sort_index(), rtol=1e-7)
    assert (A.recovered == a.recovered.sort_index()).all()
    trans = A[
        [
            "name",
            "points",
            "nights",
            "median_run_h",
            "span_d",
            "ref_h",
            "ref_source",
            "reference_status",
            "mp3c",
        ]
    ].copy()
    for k, r in abc.items():
        for col in [
            "P_h",
            "common",
            "match",
            "recovered",
            "fail",
            "predictive",
            "exploratory",
            "blind_ratio",
        ]:
            trans[k + "_" + col] = r[col]
        if k != "A":
            trans[k + "_select_change"] = r.common.astype(int) - A.common.astype(int)
            trans[k + "_recovery_change"] = r.recovered.astype(
                int
            ) - A.recovered.astype(int)
            trans[k + "_peak"] = [
                distance(p, b, t)[3] for p, b, t in zip(r.P_h, A.P_h, A.span_d)
            ]
    trans["BC_peak"] = [distance(p, b, t)[3] for p, b, t in zip(C.P_h, B.P_h, A.span_d)]
    trans["BC_delta_T"] = abs(24 / C.P_h - 24 / B.P_h) * A.span_d
    trans.to_csv("paired_transitions.csv")
    counts = []
    for k, r in abc.items():
        for gate in ["common"] if k == "A" else ["common", "predictive", "exploratory"]:
            for lab, mask in [
                ("all", np.ones(len(r), bool)),
                ("adopted", r.ref_h.notna()),
                ("le12", r.ref_h <= 12),
                ("12to24", (r.ref_h > 12) & (r.ref_h <= 24)),
                ("gt24", r.ref_h > 24),
                ("unadopted", r.ref_h.isna()),
            ]:
                s = r[gate].eq(True) & mask
                ac = A.common & mask
                success = s & r.match.isin(["direct", "doubled"])
                wrong = s & (r.match == "disagree")
                baseline = A.recovered & mask
                counts.append(
                    dict(
                        model=k,
                        selection=gate,
                        reference_group=lab,
                        denominator=int(mask.sum()),
                        accepted=s.sum(),
                        retained=(s & ac).sum(),
                        added=(s & ~ac).sum(),
                        lost=(~s & ac).sum(),
                        direct=(s & (r.match == "direct")).sum(),
                        doubled=(s & (r.match == "doubled")).sum(),
                        recovered=success.sum(),
                        mismatch=wrong.sum(),
                        mismatch_ids="|".join(map(str, r.index[wrong])),
                        gain=(success & ~baseline).sum(),
                        loss=(~success & baseline).sum(),
                        gain_ids="|".join(map(str, r.index[success & ~baseline])),
                        loss_ids="|".join(map(str, r.index[~success & baseline])),
                    )
                )
    rec = pd.DataFrame(counts)
    assert list(rec.recovered[:6]) == [80, 80, 74, 6, 0, 0] and list(
        rec.denominator[:6]
    ) == [846, 536, 331, 88, 117, 310]
    assert list(rec.accepted[:2]) == [85, 81]
    rec.to_csv("recovery.csv", index=False)
    focus = df[df.number.isin(five)].copy()
    for label in ["A", "native", "draft"]:
        focus[
            [
                label + "_" + x
                for x in ["shift_s", "fraction", "delta_T", "peak", "flag_changed"]
            ]
        ] = [
            (*distance(row.P_h, x.P_h, row.span_d), row.common != x.common)
            for row in focus.itertuples()
            for x in [
                allrows.loc[
                    (
                        (
                            row.series
                            if label == "A"
                            else "native" if label == "native" else "illustrated"
                        ),
                        row.number,
                        row.model if label == "native" else "A",
                    )
                ]
            ]
        ]
    focus.sort_values(["number", "series", "model"]).to_csv(
        "five_targets.csv", index=False
    )
    points = pd.read_parquet("native.parquet")
    shortlist = (
        (~A.common)
        & (~A.index.isin(five))
        & (B.common | C.common | B.exploratory.eq(True) | C.exploratory.eq(True))
    )
    audit = []
    for k in A.index[shortlist]:
        d = points[points.number == k]
        cache = pickle.load(open(f"cache/native_{k}.pkl", "rb"))[0]
        if (
            pd.isna(A.at[k, "ref_h"])
            and (B.at[k, "common"] or C.at[k, "common"])
            and pd.isna(A.at[k, "double_h"])
        ):
            idx = (pop.number == k) & (pop.model == "A")
            for name, v in local_a(d, cache["A"][0]).items():
                pop.loc[idx, name] = v
                A.loc[k, name] = v
        for m in "BC":
            q, r = cache[m]
            measures = inspect(d, q)
            flag = (
                measures["field_share"] >= 0.5
                or measures["night_share"] >= 0.5
                or measures["residual_span"] >= r["amplitude_mag"] / 2
            )
            audit.append(
                dict(
                    number=k,
                    model=m,
                    reference_status=A.at[k, "reference_status"],
                    flag=flag,
                    **measures,
                )
            )
    pop.to_csv("model_results.csv", index=False)
    audit = pd.DataFrame(audit)
    audit.to_csv("field_checks.csv", index=False)
    out = trans[shortlist & A.ref_h.isna()].copy()
    for key in [
        "double_h",
        "long_err",
        "delta_bic_odd_at_2P",
        "alternative_h",
        "sigma_h",
        "delta_bic_next",
    ]:
        out["A_" + key] = A[key]
    for m, data in [("B", B), ("C", C)]:
        for key in [
            "sigma_h",
            "double_h",
            "long_err",
            "delta_bic_odd_at_2P",
            "delta_bic_next",
            "delta_bic_null",
            "amplitude_mag",
            "same_fraction",
            "family_fraction",
            "absolute_ratio",
            "loo_daily",
            "G",
            "G_bound",
            "G_weak",
            "G_peak_switch",
            "alternative_h",
        ]:
            out[m + "_" + key] = data[key]
        if len(audit):
            z = audit[audit.model == m].set_index("number")
            for key in ["flag", "field_share", "night_share", "residual_span"]:
                out[m + "_" + key] = z[key]

    def group(r):
        if not (r.B_predictive or r.C_predictive):
            return (
                "exploratory"
                if r.B_exploratory or r.C_exploratory
                else "poor_prediction"
            )
        if not (r.B_predictive and r.C_predictive):
            return "single_model"
        if r.BC_peak != "same":
            return r.BC_peak
        if r.reference_status == "entry_without_adoption":
            return "reference_issue"
        if r.B_flag or r.C_flag:
            return "field_or_night"
        if r.B_loo_daily or r.C_loo_daily or r.C_G_peak_switch:
            return "competing_peak"
        return "priority"

    out["tier"] = [group(r) for r in out.itertuples()]
    out["worst_prediction"] = out[["B_blind_ratio", "C_blind_ratio"]].max(
        axis=1, skipna=False
    )
    order = "priority competing_peak field_or_night single_model harmonic daily different reference_issue exploratory poor_prediction".split()
    out["order"] = out.tier.map(dict(zip(order, range(len(order)))))
    out.sort_values(["order", "worst_prediction"]).drop(columns="order").to_csv(
        "candidates.csv"
    )
    print(
        rec.query("reference_group in ['all','adopted']")
        .iloc[:, :16]
        .to_string(index=False)
    )
    print(out[["tier", "mp3c", "B_P_h", "C_P_h", "B_fail", "C_fail"]].to_string())
    print(
        a.reference_status.value_counts(), a.loc[a.ref_h.isna(), "mp3c"].value_counts()
    )


if __name__ == "__main__":
    make()
