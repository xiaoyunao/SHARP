import pandas as pd, numpy as np
from pathlib import Path


def read(name):
    return pd.read_csv("private/" + name, low_memory=False)


read("refs.csv").to_csv("reference_snapshots.csv", index=False)
cov = read("stats.csv").set_index("night").drop(columns="gated").astype(int)
a = read("ledger.csv")
a["night_dir"] = a.night
a.night = a.noon_night.astype(int)
a["valid_comets"] = read("valid.csv").current_comets
cov["directory"] = a.groupby("night").night_dir.first()
cov["max_corner_deg"] = a.groupby("night").radius.max()
cov["comets_valid_max"] = a.groupby("night").valid_comets.max()
cov["frames_partial_comet"] = a.valid_comets.gt(0).groupby(a.night).sum()
cov["satellite_coverage"] = cov.frames
cov["satellite_cones"] = (
    read("cones.csv").ix.map(a.night).value_counts().reindex(cov.index, fill_value=0)
)
cov["confirmed_moon_rows"] = (
    read("moons.csv")
    .query("confirmed")
    .night.value_counts()
    .reindex(cov.index, fill_value=0)
)
cov["gaia_saved"] = cov["mask"] - cov.added
cov["prior_complete_inputs"] = cov.attempted.eq(0)
cov["full_new_astorb"] = False
cov["full_comet"] = False
assert cov.frames.eq(cov["mask"] + cov.residual_gate).all()
cov.to_csv("coverage_by_night.csv")
b = pd.read_csv("track_crosswalk.csv", low_memory=False)
f = read("paths.csv.gz")
for filename in ["fits", "gaia", "shape"]:
    d = read(filename + ".csv")
    f = f.merge(d, on="member_hash", how="left", validate="1:1")
f = f.merge(
    b[
        [
            "member_hash",
            "catalog",
            "psf",
            "completed",
            "retained",
            "status",
            "review_state",
            "historical_group",
            "paper_use",
        ]
    ],
    on="member_hash",
    how="left",
    validate="1:1",
)
assert f.gaia.notna().equals(f.parallel.notna()) and f.fit_ok.notna().equals(
    f.parallel.notna()
)
f["cat_vote"] = f.cat_new.fillna(
    f.catalog.replace({"bad": "abnormal", "unknown": "review"})
)
f["psf_vote"] = f.psf_new.fillna(
    f.psf.replace({"bad": "abnormal", "unknown": "review"})
)
f["morph_source"] = np.select(
    [f.cat_new.notna(), f.catalog.notna()], ["rerun", "archived_votes"], "unavailable"
)
bad = f.cat_vote.eq("abnormal")
reject = f.psf_vote.eq("abnormal")
f["first"] = np.select(
    [
        f.asteroid,
        f.moon,
        f.fit_ok.eq(False),
        f.gaia.eq(True),
        f.cat_vote.isna(),
        bad,
        f.cat_vote.ne("normal"),
        reject,
        f.psf_vote.ne("normal"),
        f.parallel.eq("likely"),
    ],
    [
        "frozen_asteroid",
        "satellite",
        "orbit_failed",
        "gaia_repeat",
        "missing_morphology",
        "catalog_reject",
        "catalog_unknown",
        "psf_reject",
        "psf_unknown",
        "pointing_reject",
    ],
    "survive_partial",
)
f["manual"] = np.select(
    [f.retained.eq(True), f.completed.eq(True)],
    ["retained", "other_completed"],
    "no_completed_science_review",
)
f["needs_review"] = f["first"].isin(
    ["survive_partial", "psf_unknown", "catalog_unknown", "missing_morphology"]
) & ~f.completed.eq(True)
f["needs_rerun"] = f["first"].isin(
    ["psf_unknown", "catalog_unknown", "missing_morphology"]
)
f.to_csv(
    "path_evidence.csv.gz", index=False, compression={"method": "gzip", "mtime": 0}
)
s = cov[["frames", "mask", "groups", "multi", "pairs", "paths", "unique_paths"]].copy()
s = s.reindex(
    s.index.union(pd.Index(b.night.unique(), name="night")).sort_values(), fill_value=0
)


def count(label, t):
    s[label] = t.night.value_counts().reindex(s.index, fill_value=0)


for k, g in f.groupby("first"):
    count(k, g)
for k, g in f.groupby("parallel"):
    count("parallel_" + k, g)
for k, g in b.groupby("status"):
    count("archive_" + k, g)
for k in ["asteroid", "moon", "fit_ok", "gaia", "needs_review", "needs_rerun"]:
    count("all_" + k, f[f[k].eq(True)])
count("fit_and_clear_gaia", f[f.fit_ok.eq(True) & f.gaia.eq(False)])
count("survive_completed", f[f["first"].eq("survive_partial") & f.completed.eq(True)])
count("survive_needs_manual", f[f["first"].eq("survive_partial") & f.needs_review])
count(
    "survive_prior_identified",
    f[f["first"].eq("survive_partial") & f.paper_use.eq("identified")],
)
count("archive_total", b[b.status.notna()])
count("archive_standard", b[b.standard.eq(True)])
count("annual_science", b[b.science_link.eq(True)])
count("annual_completed", b[b.completed.eq(True)])
count("annual_retained", b[b.retained.eq(True)])
count("archive_missing", b[b.archive_join == "left_only"])
assert s.sum().archive_total == len(b.dropna(subset="status"))
s.loc["TOTAL"] = s.sum()
s.to_csv("stage_counts.csv")
print(s.loc["TOTAL"].to_dict())
print(pd.crosstab(f["first"], f.manual))
print(
    "parallel",
    pd.crosstab(
        f[f.parallel == "likely"]["first"], f[f.parallel == "likely"].standard_only
    ),
)
print(
    "missing nights",
    sum((s.archive_total == 0) & (s.archive_missing > 0)),
    s[s.archive_total == 0].archive_missing.sum(),
)
print("cache", cov.prior_complete_inputs.sum(), cov.frames_partial_comet.sum())
f[f["first"].eq("survive_partial") & f.needs_review].sort_values(
    ["night", "member_hash"]
).to_csv("manual_queue.csv", index=False)
