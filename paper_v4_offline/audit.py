from pathlib import Path
import pandas as pd, numpy as np, hashlib

A = Path("../paper_revision_20261115")


def read(name):
    return pd.read_csv("private/" + name, low_memory=False)


def hashed(n, files, ids):
    members = sorted(
        f.split(".fits")[0] + "_cat.fits.gz:" + str(int(float(i)))
        for f, i in zip(files, ids, strict=True)
    )
    return hashlib.sha256((str(n) + "|" + "|".join(members)).encode()).hexdigest()


def scoped(a):
    a.night = a.night.astype(int)
    return (
        a.merge(read("skip.csv").assign(omit=1), how="left", validate="m:1")
        .query("omit!=1")
        .drop(columns="omit")
    )


a = scoped(
    pd.read_parquet(
        A / "tables/annual_candidate_states.parquet",
        columns=[
            "night",
            "trk_sub",
            "science_link",
            "physical_night",
            "review_state",
            "retained",
            "image_names",
            "objids",
            "qualified",
            "distinct_exposures",
            "n_obs",
            "physical_nights",
        ],
    )
)
a["member_hash"] = [
    hashed(r.night, r.image_names.split(";"), r.objids.split(";"))
    for r in a.itertuples()
]
identity = scoped(
    pd.read_csv(
        "../paper_followup_20261219/tables/identity_by_track.csv",
        usecols=["night", "trk_sub", "historical_group", "paper_use"],
    )
)
a = a.merge(identity, on=["night", "trk_sub"], how="left", validate="1:1")
a["completed"] = a.science_link & a.review_state.ne("review_completion_not_evidenced")
v = read("reviews.csv.gz")
h = scoped(pd.read_csv("private/hist.csv.gz", low_memory=False))


def vote(col):
    req = max(2, (2 * len(col) + 2) // 3)
    bad = col.eq(True).sum()
    return (
        "bad"
        if bad >= req
        else "unknown" if bad + col.isna().sum() >= req else "normal"
    )


hist = []
for (night, trk), g in h.groupby(["night", "trk_sub"]):
    hist.append(
        dict(
            member_hash=hashed(night, g.image_name, g.objID),
            catalog=vote(g.catalog_bad),
            psf=vote(g.psf_bad),
            historical=g.decision.iloc[0],
        )
    )
hist = pd.DataFrame(hist)
f = read("paths.csv.gz")
print("dupes", *[d.member_hash.duplicated().sum() for d in (a, v, hist, f)])


def unique(d):
    assert d.member_hash.is_unique, "Resolve duplicate member sets before publishing"
    return d


b = (
    unique(a)
    .merge(
        unique(v),
        on="member_hash",
        how="outer",
        suffixes=["", "_review"],
        indicator="archive_join",
    )
    .merge(unique(hist), on="member_hash", how="outer")
)
b = b.merge(
    f[["member_hash", "parallel", "asteroid", "moon", "standard_only", "night"]].rename(
        columns={"night": "link_night"}
    ),
    on="member_hash",
    how="left",
)
b["night"] = b.night.fillna(b.night_review)
b["id_conflict"] = b.archive_join.eq("both") & b.trk_sub.ne(b.archive_id)
b["fresh_member_match"] = b.link_night.notna()
print(
    b.groupby(
        ["archive_join", "science_link", "completed", "standard"],
        dropna=False,
        observed=True,
    ).size()
)
print(
    "conflict",
    b.id_conflict.sum(),
    b.night.isna().sum(),
    b.fresh_member_match.sum(),
    len(hist),
)
print(b.groupby(["status", "completed"], dropna=False).size())
print("historical", b.groupby(["catalog", "psf"]).size())
print(
    "mode",
    a[~a.science_link]
    .groupby(["qualified", "distinct_exposures", "n_obs"])
    .size()
    .head(8),
)
print("positive", b.groupby(["vote", "retained", "completed"], dropna=False).size())
b.drop(columns=["image_names", "objids", "trk_sub", "archive_id"]).to_csv(
    "track_crosswalk.csv", index=False
)
keys = ["night", "object", "group", "start"]
c = read("controls.csv.gz")
old = pd.read_csv(
    "private/old.csv.gz", names=keys + ["size", "old", "old_extra", "old_span"]
)
c = c.merge(old, how="outer", on=keys, validate="1:1", indicator=True)
assert c._merge.eq("both").all()
c = c.merge(
    read("linked.csv").assign(linked=1),
    on=["night", "object"],
    how="left",
    validate="m:1",
)
print("controls changed", c.status.ne(c.old).sum())
c["changed"] = c.status.ne(c.old)
c["linked"] = c.linked.eq(1)
rows = []
for cohort, d in [
    ("all", c),
    ("standard_seeds", c[c.standard]),
    ("linked_object_night", c[c.linked]),
    ("standard_linked", c[c.standard & c.linked]),
]:
    extra = d.extra.ge(5)
    span = d.reverse_limit_px.notna()
    screen = d.status.isin(["possible", "likely"])
    for stage, mask in [
        ("all", d.status.notna()),
        ("one_extra", d.extra.ge(1)),
        ("five_extra", extra),
        ("five_and_span", extra & span),
        ("reverse_any", screen),
        ("reverse_five_span", screen & extra & span),
        (
            "fit_both",
            d.reindex(columns=["pointing_arcsec", "linear_arcsec"]).notna().all(axis=1),
        ),
        ("likely", d.status.eq("likely")),
        ("changed", d.changed),
    ]:
        t = d[mask]
        rows.append(
            dict(
                cohort=cohort,
                stage=stage,
                windows=len(t),
                objects=t.object.nunique(),
                nights=t.night.nunique(),
                object_nights=len(t.drop_duplicates(["night", "object"])),
            )
        )
pd.DataFrame(rows).to_csv("known_control.csv", index=False)
