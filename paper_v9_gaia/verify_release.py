"""Fast portable checks for a published checkout. No station inputs required."""

from pathlib import Path
import csv, gzip, hashlib, math


def read(name):
    op = gzip.open if name.endswith(".gz") else open
    with op(name, "rt") as f:
        return list(csv.DictReader(f))


def tab(name):
    return read("tables/" + name + ".csv")


v = {
    r["key"]: r["post_gaia_tex"]
    for r in read("manuscript/review_inventory.csv")
    if r["verified"] == "yes" and r["evidence"]
}
assert len(v) == 126
macros = Path("manuscript/sample_values.tex").read_text()
for k, x in v.items():
    assert "SHARPvalue@" + k + r"\endcsname{" + x + "}" in macros


def count(k):
    return int(v[k].replace(",", ""))


assert sum(int(r["distinct"]) for r in tab("global_ids")) == 1811709771
assert sum(int(r["sum"]) for r in tab("by_month")) == count("positions")
assert sum(
    int(r["known_detections"]) for r in read("plot/fig03_known_ecliptic_nside128.csv")
) == count("positions")
for col, k in [("N", "asteroids"), ("Multi", "multi"), ("Pos", "positions")]:
    assert sum(int(r[col]) for r in tab("after_regions")) == count(k)
a = tab("after_selected")
assert len(tab("after_references")) == count("searched")
assert len(a) == count("accepted") and sum(bool(x["ref_h"]) for x in a) == count(
    "withRef"
)
assert sum(x["recovered"] == "True" for x in a) == count("matches")
assert {x["number"] for x in a if not x["ref_h"]} == {
    "80605",
    "159781",
    "190434",
    "194592",
}
assert {x["number"] for x in a if x["ref_h"] and x["recovered"] == "False"} == {"1557"}
points = read("plot/data/illustrated_epochs.csv")
assert len(points) == len(set(r["input_row"] for r in points)) == 335
for row in read("plot/data/illustrated_fits.csv"):
    k = row["number"]
    assert (
        sum(r["number"] == k for r in points)
        == int(row["points"])
        == count("a" + k + "Points")
    )
    assert (k == "104179") == (row["selected"] == "False")
assert len(tab("profile_controls")) == count("ctrlTotal")
assert len(tab("triplet")) == 3
assert not list(Path("manuscript").rglob("*sampling*"))
if Path("SHA256SUMS").exists():
    for line in Path("SHA256SUMS").read_text().splitlines():
        h, f = line.split("  ", 1)
        assert hashlib.sha256(Path(f).read_bytes()).hexdigest() == h, f
print(
    "OK: Gaia, figures, Table 2–4 totals, 126 macros, selection, references, 335 illustrated points, ghost and manifest"
)
