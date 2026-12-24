"""Scratch replay of frozen numerical steps only. No operational launcher."""

from inventory import ledger, base
import subprocess, sys, os, hashlib, json
from pathlib import Path

frozen = Path("private/frozen")
for r in json.loads((frozen / "source_manifest.json").read_text()):
    assert (
        hashlib.sha256((frozen / Path(r["source"]).name).read_bytes()).hexdigest()
        == r["sha256"]
    )
dst = Path("private/replay").absolute()
python = os.environ["HL_PYTHON"]


def run(label, *args):
    subprocess.run([python, str(frozen / (label + ".py")), *map(str, args)], check=True)


for n in sys.argv[1:]:
    good = ledger().query("night==@n")
    d = dst / n
    mask = d / "mask_gaia"
    rr = d / "rr_links"
    td = d / "tracklets_linreproj"
    td.mkdir(parents=True, exist_ok=False)
    raw = d / "L2"
    raw.mkdir()
    for file in good.catalog:
        src = base(n) / n / "L2" / file
        assert src.is_file()
        (raw / file).symlink_to(src)
    assert n in ["20260414", "20260605", "20260404"]
    run(
        "mask_gaia",
        n,
        "--root",
        dst,
        "--gaia-dir",
        os.environ["GAIA_DIR"],
        "--out-root",
        dst,
        "--gaia-cone-deg",
        5,
        "--match-arcsec",
        1.5,
        "--pm-zp",
        2016,
        "--hdu-header",
        1,
        "--mag-psf-max",
        21,
        "--require-flag0",
        "--nproc",
        6,
        "--log",
        mask / "mask_gaia.log",
    )
    run(
        "make_tracklet_linreproj",
        n,
        "--root",
        dst,
        "--input-subdir",
        "mask_gaia",
        "--outdir",
        td,
        "--mag-max",
        0,
        "--vmin",
        3,
        "--vmax",
        63,
        "--dmag-max",
        1,
        "--r-static",
        2,
        "--min-repeat",
        2,
        "--erode-pix",
        30,
        "--fallback-margin",
        0.1,
        "--hdu",
        1,
        "--nproc",
        6,
        "--edge-pix",
        500,
        "--skip-common-area",
        "--max-tracklets-per-group",
        100000,
        "--log",
        td / "make_tracklet.log",
    )
    allpairs = td / f"tracklets_{n}_ALL.fits"
    run(
        "merge_tracklets_night",
        n,
        "--root",
        dst,
        "--tracklet-dir",
        td,
        "--out",
        allpairs,
        "--overwrite",
        "--write-index",
        "--allow-empty",
    )
    run(
        "run_linear_links_from_tracklets",
        "--infile",
        allpairs,
        "--outdir",
        rr,
        "--speed-thresh-arcsec-per-hour",
        5,
        "--direction-thresh-deg",
        10,
        "--require-shared-endpoint",
    )
    run(
        "orbit_confirm_links",
        "--rr-dir",
        rr,
        "--tracklets",
        allpairs,
        "--cores",
        6,
        "--log-every",
        500,
    )
    print("recovered", n)
