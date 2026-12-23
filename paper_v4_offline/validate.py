"""Public-table consistency checks. No survey data or remote access required."""

import pandas as pd
import numpy as np
from pathlib import Path

s = pd.read_csv("stage_counts.csv", index_col=0)
tot = s.loc["TOTAL"]
assert (tot == s.drop("TOTAL").sum()).all()
c = pd.read_csv("coverage_by_night.csv")
assert len(c) == c.night.nunique() == 168
assert c.frames.sum() == 53398 and (c.frames == c["mask"] + c.residual_gate).all()
assert (c.max_corner_deg < 2.2).all() and (c.satellite_coverage == c.frames).all()
assert (c.gaia_saved + c.added == c["mask"]).all()
f = pd.read_csv("path_evidence.csv.gz", low_memory=False)
assert f.member_hash.nunique() == len(f) == tot.unique_paths
assert f["first"].notna().all()
for stage, group in f.groupby("first"):
    assert len(group) == tot[stage]
u = f[~(f.asteroid | f.moon)]
assert u.fit_ok.notna().all() and u.gaia.notna().all()
assert u[u.parallel.eq("likely")].cat_new.notna().all()
assert set(f.query("first=='pointing_reject'").psf_vote) <= {"normal"}
assert (f.query("first=='pointing_reject'").parallel == "likely").all()
t = pd.read_csv("track_crosswalk.csv", low_memory=False)
assert len(t) == t.member_hash.nunique()
assert (
    t.status.notna().sum() == tot.archive_total
    and t.completed.sum() == tot.annual_completed
)
assert not t.id_conflict.any()
assert t.member_hash.isin(f.member_hash).equals(t.fresh_member_match)
d = pd.read_csv("known_control.csv")
for _, z in d.groupby("cohort"):
    v = z.set_index("stage").windows
    assert (
        v["all"]
        >= v.one_extra
        >= v.five_extra
        >= v.five_and_span
        >= v.reverse_five_span
        >= v.fit_both
        >= v.likely
    )
    assert v.reverse_five_span <= v.reverse_any
p = pd.read_csv("five_point_review.csv")
assert p.groupby("key").size().tolist() == [48, 52, 65, 97, 77]
assert p.input_row.is_unique and p.sep_as.max() < 1 and p.xy_delta_px.max() < 1e-5
assert p.mid_delta_s.abs().max() < 1e-4 and p.mag_delta.abs().max() < 1e-6
assert p.lt_delta_s.notna().all() and p.emit_closure_s.abs().max() < 1e-4
a = pd.read_csv("seven_alias_review.csv")
l = pd.read_csv("leave_night.csv")
assert a.number.nunique() == 7 and a.groupby("number").peak.nunique().min() >= 16
assert np.isfinite(a.bic).all() and np.allclose(a.query("peak=='P'").delta_bic, 0)
assert (
    l.groupby(["number", "peak"]).removed.nunique().sort_index()
    == a.set_index(["number", "peak"]).nights.sort_index()
).all()
assert a.odd_p_night.between(0, 1).all()
assert (a.continuous_h > 0).all()
print(
    "PASS",
    len(c),
    "nights",
    len(f),
    "paths",
    len(t),
    "crosswalk",
    len(p),
    "points",
    len(a),
    "fits",
    len(l),
    "leave-night fits",
)
queue = pd.read_csv("manual_queue.csv")
assert set(queue.member_hash) == set(
    f.loc[f["first"].eq("survive_partial") & f.needs_review, "member_hash"]
)
assert len(queue) == tot.survive_needs_manual
assert p.ref_count.min() >= 10 and p.psf_on_aper4.notna().all()
assert (
    f["first"].isin(["missing_morphology", "psf_unknown", "catalog_unknown"])
    == f.needs_rerun
).all()
