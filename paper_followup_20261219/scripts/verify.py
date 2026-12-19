"""Read-only regression checks for the distributed results. Run in paper_followup_20261219."""

import hashlib, json
from pathlib import Path
import pandas as pd
import numpy as np
from pypdf import PdfReader

T = Path("tables")
A = Path("../paper_revision_20261115")


def csv(name):
    return pd.read_csv(T / (name + ".csv"))


def require(value, description):
    if not value:
        raise AssertionError(description)
    print("PASS", description)


def digest(f):
    with open(f, "rb") as r:
        return hashlib.file_digest(r, "sha256").hexdigest()


for line in Path("inputs.sha256").read_text().splitlines():
    h, p = line.split("  ", 1)
    assert h == digest(p), p
require(True, "pinned local input digests")
a = json.loads((T / "annual_audit.json").read_text())
n = csv("night_oc")
require(
    len(n) == 167
    and n.n.sum() == 797887
    and a["frames"] == 53398
    and a["physical_nights"] == 168,
    "annual exposure and association counts",
)
z = csv("loss_budget")
require(
    z.eligible.sum() == 151222
    and z.strict.sum() == 112029
    and z.failed.sum() == 39193
    and a["ambiguous_keys"] == 19,
    "independent identity and recovery totals",
)
s = csv("matched_three_exposures")
for name, count, pairs in [
    ("endpoints", 4833, 11223),
    ("identical triplet", 4813, 11176),
]:
    b = s[s.selection == name]
    require(
        b.n.sum() == count and b.pairs.sum() == pairs and b.iloc[0].hits == 11, name
    )
sens = csv("matched_sensitivity").set_index("selection")
require(
    sens.loc["triplets step<2", "n"] == 315
    and sens.loc["triplets 3-3.5", "n"] == 205
    and sens.loc["triplets span 50-90", "n"] == 4370,
    "sensitivity restrictions applied independently",
)
r = pd.read_parquet(T / "recovery_by_stage.parquet")
require(
    len(r) == 6 * 22458
    and r.field.nunique() == 2131
    and r.groupby("sid").size().eq(6).all(),
    "six settings on the same complete exposures",
)
f = csv("ablation")
for row in f[f["sample"] == "all"].itertuples():
    v = r[(r.radius == row.radius) & (r.speed == row.speed)]
    assert (
        sum(v.stage == "recovered") == row.strict
        and sum(v.passed_quality) == row.quality
    )
require(
    f.loss.sum() == 0
    and f.query('sample=="under5" and speed==3 and radius==2').iloc[0].self_match
    == 409,
    "stage and short-arc tallies",
)
c = csv("ablation_cost")
require(
    len(c) == 6
    and c.cap.sum() == 0
    and (c.total == c.pure + c.incomplete + c.mixed + c.ambiguous).all()
    and c.area.min() > 18000,
    "full-field chain accounting and WCS areas",
)
x = csv("identity_by_track")
o = pd.read_csv(T / "identity_by_observation.csv.gz")
require(
    len(x) == 114
    and x.case_id.is_unique
    and len(o) == 354
    and x.wamo_n.sum() == 171
    and x.n_obs.sum() == 354
    and (
        x.set_index("case_id").n_obs.sort_index() == o.groupby("case_id").size()
    ).all(),
    "one-to-one candidate and observation joins",
)
require(
    len(x.query('paper_use=="unresolved"')) == 32
    and len(csv("identity_by_object")) == 23
    and len(csv("later_group")) == 12,
    "record identities and provisional neighbors kept separate",
)
q = csv("review_coverage")
require(
    q.automatic.sum() == 8032
    and q.pending.sum() == 2286
    and q.retained.sum() == 114
    and len(pd.read_csv(T / "review_index.csv.gz")) == 2286,
    "review coverage and image index",
)
require(
    csv("grid").n.sum() == 1855
    and len(csv("scheduler_by_night")) == 168
    and len(csv("depth_validation")) == 219,
    "design, execution and photometric scopes",
)
require(
    csv("site_time_trace").recovered.sum() == 53120
    and len(csv("ephemeris_controls")) == 162
    and len(csv("distant28")) == 28,
    "time and station checks",
)
a = PdfReader(A / "figures/fig01_exposure.pdf").pages[0]
b = PdfReader("figures/fig01_exposure.pdf").pages[0]
same = (
    lambda k: a["/Resources"]["/XObject"][k].get_data()
    == b["/Resources"]["/XObject"][k].get_data()
)
require(
    a.mediabox == b.mediabox
    and a.get_contents().get_data() == b.get_contents().get_data()
    and not same("/Im1")
    and all(same("/Im" + str(i)) for i in range(2, 6))
    and all(
        d["outside"] == 0
        for d in json.loads((T / "fig01_diff.json").read_text()).values()
    ),
    "one changed raster and unchanged page commands",
)
require(
    len(PdfReader("SHARP_results.pdf").pages) == 4
    and all(len(PdfReader(p).pages) == 1 for p in Path("figures").glob("*.pdf")),
    "paper supplement and figures readable",
)
for p in T.iterdir():
    if ".csv" in p.name:
        v = pd.read_csv(p, nrows=2)
        assert not set(v.columns) & {
            "obs80",
            "ra",
            "dec",
            "ras_deg",
            "decs_deg",
            "submission_id",
            "source_gif",
        }, p
require(True, "no private position or receipt fields in CSV headers")
