"""Link archive, public MPC records and contemporary predictions. Keep raw positions private."""

import json
from datetime import datetime, timezone, timedelta
from collections import defaultdict
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord
from astropy.time import Time
from ephem import data
from annual import A, P, T, sep

m = data().merge(
    pd.read_csv(P / "horizons.csv"), on=["trk_sub", "seq"], how="left", validate="1:1"
)
m["original_mjd"] = [float(r.mjds.split(";")[r.seq]) for r in m.itertuples()]
m["archive_minus_mid_s"] = (m.original_mjd - m.mid) * 86400
m["old_position_delta"] = [
    (
        sep(
            r.ra,
            r.dec,
            float(r.ras_deg.split(";")[r.seq]),
            float(r.decs_deg.split(";")[r.seq]),
        )
        if pd.notna(r.ras_deg)
        else np.nan
    )
    for r in m.itertuples()
]
print(
    "times",
    m.archive_minus_mid_s.describe().to_dict(),
    "archived positions",
    m.old_position_delta.describe().to_dict(),
)
bundle = json.loads((P / "wamo.json").read_text())
w = {k: v for item in bundle["found"] for k, v in item.items()}
rows = []
for tid, b in m.groupby("trk_sub"):
    hits = defaultdict(dict)
    for rec in w.get(tid + " 327", []):
        line = rec.get("obs80") or ""
        if (
            len(line) != 80
            or line[77:] != "327"
            or rec["status"] not in ("P", "p")
            or not rec.get("iau_desig")
        ):
            continue
        y, month, day = line[15:32].split()
        t = Time(
            datetime(int(y), int(month), 1, tzinfo=timezone.utc)
            + timedelta(days=float(day) - 1)
        ).mjd
        xy = SkyCoord(
            line[32:44].strip(), line[44:56].strip(), unit=("hourangle", "deg")
        )
        d = sep(b.ra, b.dec, xy.ra.deg, xy.dec.deg)
        ix = np.flatnonzero((abs(b.original_mjd - t) * 86400 <= 20) & (d <= 1))
        if len(ix) == 1:
            hits[rec["iau_desig"]][ix[0]] = rec
    valid = {k: v for k, v in hits.items() if len(v) == len(b)}
    assert len(valid) <= 1
    name, obs = next(iter(valid.items()), ("", {}))
    refs = "|".join(sorted(set(r["ref"] for r in obs.values() if r.get("ref"))))
    status = "".join(sorted(set(r["status"] for r in obs.values())))
    disc = any(r["status"] == "P" and r["obs80"][12] == "*" for r in obs.values())
    rows.append(
        dict(
            trk_sub=tid,
            checked_utc=bundle["date"],
            wamo=name,
            wamo_status=status,
            refs=refs,
            published_star_flag=disc,
            wamo_n=len(obs),
        )
    )
m = m.merge(pd.DataFrame(rows), on="trk_sub")
m["historical_group"] = m.identity_status.fillna("morphology_reject")
m["cause"] = np.select(
    [
        m.iau_designation.eq("5599"),
        m.historical_group.eq("identified_minor_planet"),
        m.historical_group.eq("identity_pending"),
        m.historical_group.eq("morphology_reject"),
    ],
    ["D_history_1p5_miss", "D_history_missing", "D_identity_pending", "D_shape_reject"],
    default="non_asteroid",
)
m["case_id"] = m.groupby(["night", "trk_sub", "linkage_id"]).ngroup() + 1
print(
    "changes",
    m[m.wamo.ne(m.iau_designation.fillna(""))][["trk_sub", "wamo", "iau_designation"]]
    .drop_duplicates()
    .to_string(index=False),
)
print(
    "WAMO",
    m.groupby("wamo_status").trk_sub.nunique(),
    m.groupby("historical_group").agg(
        links=("trk_sub", "nunique"), points=("seq", "size")
    ),
)
m["replay_status"] = m.verdict
keep = "case_id night physical_night trk_sub linkage_id n_obs auto_screen human_positive replay_status historical_group iau_designation identity_checked_utc mpc_status mpc_publication checked_utc wamo wamo_status refs published_star_flag wamo_n cause".split()
track = m.drop_duplicates("case_id")[keep].merge(
    m.groupby("case_id")
    .agg(
        oc_median=("oc", "median"),
        oc_max=("oc", "max"),
        first_mjd=("mid", "min"),
        last_mjd=("mid", "max"),
    )
    .reset_index()
)
track.to_csv(T / "identity_by_track.csv", index=False)
track[track.iau_designation.notna()].groupby(
    ["historical_group", "iau_designation"]
).agg(
    links=("case_id", "size"),
    nights=("night", "nunique"),
    points=("n_obs", "sum"),
    first=("first_mjd", "min"),
    last=("last_mjd", "max"),
).to_csv(
    T / "identity_by_object.csv"
)
m["pred_id"] = pd.to_numeric(m.pred_id, errors="coerce")
m["verified5599"] = m.pred_id.eq(5599) & m.iau_designation.eq("5599")
m.loc[~m.verified5599, ["pred_id", "pred_sep", "pred_v"]] = np.nan
m["full_position_verified"] = m.old_position_delta.le(0.01).where(
    m.old_position_delta.notna()
)
m["nearest_old_minus_new"] = m.pred_sep - m.oc
m["exposure_token"] = m.groupby(["night", "image"]).ngroup()
m["historical_origin"] = np.where(m.full, "full_L2", "post_Gaia_archive")
m[
    [
        "case_id",
        "seq",
        "exposure_token",
        "mid",
        "archive_minus_mid_s",
        "historical_origin",
        "old_position_delta",
        "rows",
        "pred_id",
        "pred_sep",
        "pred_v",
        "query_utc",
        "dx",
        "dy",
        "oc",
        "east_rate",
        "north_rate",
        "v",
        "sigma3_ra",
        "sigma3_dec",
    ]
].to_csv(T / "identity_by_observation.csv.gz", index=False)
cols = "case_id seq full catalog_status local_reference_count fwhm_ratio class_ann catalog_bad psf_status reference_count heldout_count heldout_width_median width_scale delta_chi2 reduced_chi2 fit_success at_bound psf_bad replay_status".split()
m[cols].to_csv(T / "morphology_by_detection.csv.gz", index=False)
track.groupby(["auto_screen", "replay_status", "historical_group"]).agg(
    tracks=("case_id", "size"), points=("n_obs", "sum")
).to_csv(T / "morphology_summary.csv")
s = pd.read_parquet(A / "tables/annual_candidate_states.parquet")
s = s[s.science_link].copy()
s["pending"] = s.review_state.eq("review_completion_not_evidenced")
s.groupby("night").agg(
    automatic=("night", "size"),
    pending=("pending", "sum"),
    retained=("retained", "sum"),
).to_csv(T / "review_coverage.csv")
idx = pd.read_csv(A / "review_packet/review_preview_index.csv")
queue = pd.read_csv(A / "tables/candidate_review_queue.csv.gz")
keys = ["night", "trk_sub", "linkage_id"]
q = queue[keys].merge(idx.drop(columns="source_gif"), on=keys, validate="1:1")
assert len(q) == s.pending.sum() == len(queue)
q.to_csv(T / "review_index.csv.gz", index=False)
print(q.preview_state.value_counts())
objects = pd.read_parquet(P / "labels.parquet")
v = (
    objects[objects.object_key.isin(["NUMBER:1058", "NUMBER:5599", "NUMBER:282917"])]
    .groupby(["object_key", "night"])
    .agg(
        n=("oid", "size"),
        first=("epoch_mjd", "min"),
        last=("epoch_mjd", "max"),
        median_oc=("rad", "median"),
    )
    .reset_index()
)
v.merge(
    pd.read_parquet(P / "objects.parquet")[["noon_night", "object_key", "hit"]],
    left_on=["night", "object_key"],
    right_on=["noon_night", "object_key"],
    how="left",
).to_csv(T / "known_context.csv", index=False)
fig, axes = plt.subplots(1, 2, figsize=(8.5, 3.3), layout="constrained")
for status, color in [
    ("reject", "#b3512e"),
    ("review", "#947331"),
    ("pass", "#155e87"),
]:
    x = m[m.verdict == status]
    for ax, a, b in zip(
        axes, ["fwhm_ratio", "width_scale"], ["class_ann", "delta_chi2"]
    ):
        ax.scatter(x[a], x[b], s=21, label=status, color=color, alpha=0.8)
for ax, x, y, title, xlab, ylab in zip(
    axes,
    [1.5, 1.3],
    [0.1, 9],
    ["Catalog screen", "Empirical PSF fits"],
    ["FWHM / local median", "Width scale"],
    ["Class ANN", r"$\Delta\chi^2$"],
):
    ax.axvline(x, color=".45", ls="--")
    ax.axhline(y, color=".45", ls="--")
    ax.set(xlabel=xlab, ylabel=ylab, title=title)
axes[0].legend(fontsize=8, frameon=False)
axes[1].set_yscale("symlog", linthresh=10)
fig.savefig("figures/morphology_examples.pdf")
