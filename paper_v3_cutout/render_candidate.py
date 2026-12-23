#!/usr/bin/env python3
"""SHARP Figure 8. Use only real, calibrated exposures and their measured positions."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.visualization import ZScaleInterval
from astropy.wcs import WCS

# No absolute candidate positions are stored in this script.
CASES = {
    73: ("20260910", "00001vy", "1316", "1462", ["0299", "0321", "0343"],
         ["17550", "17338", "16917"], 21.27166, 60.551525),
    2: ("20251124", "000006v", "0", "0517", ["0034", "0070", "0097"],
        ["403", "496", "473"], 56.54473, 130.047033),
    96: ("20261013", "00001L5", "223", "1453", ["0090", "0112", "0134"],
         ["3249", "3410", "3253"], 16.38143, 61.262392),
}
SIDE = 181

def require(condition, message):
    if not condition:
        raise ValueError(message)

def read_table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def select(case, observations, identities, photometry, early):
    night, trk, link, field, ticks, ids, expected_distance, expected_span = CASES[case]
    def matching(row):
        return (row["night"], row["trk_sub"], row["linkage_id"]) == (night, trk, link)
    identity = [r for r in read_table(identities) if matching(r) and int(r["case_id"]) == case]
    require(len(identity) == 1, "Missing or ambiguous track ID")
    r = identity[0]
    screening = r["auto_screen"] if r["replay_status"] == "missing_full_catalog" else r["replay_status"]
    require(r["paper_use"] == "unresolved" and screening == "pass" and
            r["human_positive"]=="True" and r["n_obs"]=="3", "Track ineligible")
    rows = sorted([r for r in read_table(observations) if matching(r)],
                  key=lambda r: float(r["midpoint_mjd"]))
    images = [f"OBJ_MP_{field}_{tick}.fits.gz" for tick in ticks]
    require([r["image"] for r in rows] == images and [r["obj"] for r in rows] == ids,
            "Exposure or detection ID mismatch")
    require(all(r["retained_review_decision"]=="True" and r["quality"]=="True" and
                r["image_names"].split(";")==images and r["objids"].split(";")==ids and
                r["ras_deg"]==rows[0]["ras_deg"] and r["decs_deg"]==rows[0]["decs_deg"]
                for r in rows), "Inconsistent annual table")
    if case == 2:
        aug = sorted([r for r in read_table(early) if matching(r)],key=lambda r:int(r["detection_index"]))
        require([r["image_name"] for r in aug]==images and [r["obj_id"] for r in aug]==ids,
                "Historical exposure IDs do not match")
        coords = np.array([[float(r["ra_win_deg"]), float(r["dec_win_deg"])] for r in aug])
        mags = [{"seq":str(i), "measured_W":r["mag_aper4"]} for i,r in enumerate(aug)]
    else:
        coords = np.asarray([np.fromstring(rows[0][c], sep=";") for c in ("ras_deg","decs_deg")]).T
        mags = sorted([r for r in read_table(photometry) if int(r['case_id'])==case],
                      key=lambda r:int(r["seq"]))
    require(coords.shape==(3,2) and np.isfinite(coords).all(), "Missing measured celestial positions")
    times = Time([float(r["midpoint_mjd"]) for r in rows], format="mjd", scale="utc")
    xy = SkyCoord(coords[:,0], coords[:,1], unit="deg")
    shift = xy[0].separation(xy).arcsec
    span = (times[2]-times[0]).to_value("min")
    require(abs(shift[2]-expected_distance)<0.001 and abs(span-expected_span)<0.0001,
            "Positions or times disagree with the approved example")
    require([r["seq"] for r in mags]==["0","1","2"], "Missing measured magnitudes")
    results = []
    for i, name in enumerate(images):
        times.precision = 6
        result = {"image":name, "objID":int(ids[i]), "mid_UTC":times[i].isot,
                  "W":float(mags[i]["measured_W"]), "distance_from_first_arcsec":float(shift[i])}
        require(np.isfinite(result['W']), "Invalid aperture magnitude")
        results.append(result)
    return coords, results

def midpoint(h):
    if h.get("EXPSTA") and h.get("EXPEND"):
        start = Time(h["EXPSTA"], scale="utc")
        stop = Time(h["EXPEND"], scale="utc")
        return start + (stop-start)/2, (stop-start).to_value("s")
    start = Time(float(h["MJD"]), format="mjd", scale="utc")
    duration = float(h["EXPOSURE"])
    return Time(start.mjd + duration/172800.,format="mjd",scale="utc"), duration

def read_chip(l1, coords, j, meta):
    path = l1 / meta["image"]
    if not path.is_file():
        path = path.with_suffix("")
    require(path.is_file(), "Missing L1 "+meta["image"])
    with fits.open(path, memmap=False) as ff:
        img = ff["IMG"] if "IMG" in ff else ff[1]
        t, exp = midpoint(img.header)
        require(abs((t-Time(meta["mid_UTC"],scale="utc")).to_value("s")) < 0.5 and
                abs(exp-30)<1, "Exposure time mismatch "+meta["image"])
        w = WCS(img.header, naxis=2)
        require(w.has_celestial, "Missing celestial calibration")
        # Both the WCS transform and array origin are zero-based.
        positions = w.all_world2pix(coords,0)
        require(np.isfinite(positions).all(), "Invalid coordinate transform")
        px = np.rint(positions[1]).astype(int) - SIDE//2
        x0, y0 = px
        x, y = positions[j]-px
        require(0<=x0 and 0<=y0 and x0+SIDE<=img.shape[1] and y0+SIDE<=img.shape[0],
                "Cutout crosses detector edge")
        require(min(x,y,SIDE-1-x,SIDE-1-y) > SIDE*0.27, "Marker outside central cutout")
        chip = np.array(img.data[y0:y0+SIDE,x0:x0+SIDE], copy=True)
        require(chip.shape == (SIDE,SIDE), "Unexpected chip dimensions")
        require(np.all(np.isfinite(chip[round(y)-4:round(y)+5,round(x)-4:round(x)+5])),
                "Missing pixels at measured position")
        sep_pix = np.linalg.norm(positions[2]-positions[0])
        plate = (SkyCoord(*coords[0],unit="deg").separation(SkyCoord(*coords[2],unit="deg"))
                 .arcsec / sep_pix)
        require(1.05 < plate < 1.25, "Unexpected detector scale")
        limits = np.asarray(ZScaleInterval(contrast=.25).get_limits(chip[np.isfinite(chip)]))
        require(np.isfinite(limits).all() and limits[0]<limits[1], "Invalid dynamic range")
        delta = float((t-Time(meta["mid_UTC"], scale="utc")).to_value("s"))
        meta.update(common_center_xy_native_0=(positions[1]-px).tolist(), header_minus_table_s=delta, extension=img.name)
        meta.update(exptime_s=float(exp),marker_xy_native_0=[float(x),float(y)],
                    pixel_scale_arcsec=float(plate),zscale=limits.tolist(),
                    sha256_chip=hashlib.sha256(chip.tobytes()).hexdigest())
        return chip

def check_pixels(chips, frames):
    """Diagnostic measurements only. Do not recenter or alter the image."""
    yy, xx = np.indices((SIDE, SIDE))
    fields = []
    for chip, row in zip(chips, frames):
        sky = np.nanmedian(chip)
        noise = 1.4826*np.nanmedian(abs(chip-sky))
        require(noise > 0, "Bad sky statistics")
        x,y = row["marker_xy_native_0"]
        radius = np.hypot(xx-x, yy-y)
        ann = chip[(radius > 6) & (radius < 12)]
        local = np.nanmedian(ann)
        aperture = radius < 4
        weights = (chip[aperture].astype(float)-local)
        require(weights.sum() > 0, "No positive flux")
        offset = np.hypot(np.average(xx[aperture]-x,weights=weights),
                          np.average(yy[aperture]-y,weights=weights))
        # Flag extended column excursions, not individual stellar peaks.
        cols = np.flatnonzero(np.sum(abs(chip-sky)>10*noise,axis=0)>=20)
        separation = float(min(abs(cols-x))) if len(cols) else None
        peaks = (chip > sky+6*noise)
        for axis in (0,1):
            for step in (-1,1):
                peaks &= chip > np.roll(chip,step,axis)
        peaks[:4,:] = peaks[-4:,:] = False
        peaks[:,:4] = peaks[:,-4:] = False
        for col in cols:
            peaks[:,max(0,col-4):col+5] = False
        peaks &= radius > 6
        # Field coordinates relative to the common subpixel sky center.
        stars=[]
        for u,v in zip(xx[peaks],yy[peaks]):
            sel = (xx-u)**2+(yy-v)**2 <= 16
            w = np.maximum(chip[sel]-sky,0.)
            pos = np.array([np.average(grid[sel],weights=w) for grid in (xx,yy)])
            if all(np.linalg.norm(pos-other)>4 for other in stars):
                stars.append(pos)
        require(len(stars)>=3, "Insufficient comparison stars")
        fields.append(np.array(stars)-row["common_center_xy_native_0"])
        row.update(centroid_offset_px=float(offset),
                   peak_over_sky_rms=float((chip[aperture].max()-local)/noise),
                   nearest_excursion_column_px=separation,
                   high_pixels_inside_4px=int(np.sum(weights>3*noise)))
        require(offset < 1.5 and (separation is None or separation > 8),
                "Inspect marker or anomalous column")
    matched=[]
    for p in fields[0]:
        distances=[np.min(np.linalg.norm(f-p,axis=1)) for f in fields[1:]]
        if max(distances)<2:
            matched.append(max(distances))
    require(len(matched)>=3, "Insufficient common field peaks")
    return dict(common_field_peaks=len(matched),
                median_max_field_offset_px=float(np.median(matched)))

def draw(chips, frames, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # Match the dimensions, panel boundaries, grayscale and hollow green reticles
    # of the original three-exposure figure. Use physical labels only.
    plt.rcParams.update({"font.family":"DejaVu Serif", "pdf.fonttype":42, "text.usetex":False})
    width, height, margin = 1047.60, 348.48, 3.6
    size = height - 2*margin
    fig = plt.figure(figsize=(width/72,height/72), facecolor="black")
    for i,(chip,r) in enumerate(zip(chips,frames)):
        ax = fig.add_axes([((i+.5)*width/3-size/2)/width,margin/height,size/width,size/height])
        vmin,vmax = r.get("display_limits", r["zscale"])
        ax.imshow(chip,origin="lower",cmap="gray",vmin=vmin,vmax=vmax,
                  interpolation="none",resample=False)
        x,y = r["marker_xy_native_0"]
        for u,v in [(1,0),(-1,0),(0,1),(0,-1)]:
            lengths=np.array([8.,22.])*SIDE/280.
            ax.plot(x+u*lengths,y+v*lengths,color="#00ff66",lw=2.2,solid_capstyle="butt")
        style = dict(transform=ax.transAxes,ha="left",fontsize=18.5,
                     bbox=dict(facecolor="black",alpha=.6,edgecolor="none",pad=3))
        ax.text(.033,.965,Time(r["mid_UTC"],scale="utc",precision=0).isot[11:]+" UTC",va="top",color="white",**style)
        ax.text(.033,.045,rf"$W = {r['W']:.2f}$",va="bottom",color="#cdeffd",**style)
        ax.set(xlim=(-.5,SIDE-.5),ylim=(-.5,SIDE-.5))
        ax.axis("off")
    fig.savefig(path,facecolor="black",bbox_inches=None,pad_inches=0)
    plt.close(fig)

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo",type=Path,default=Path("."),
                    help="SHARP checkout including 5c360a4d and the annual tables")
    ap.add_argument("--l1",type=Path,help="Actual L1 directory for the night, or a copy of the three full L1 frames")
    ap.add_argument("--case",type=int,choices=sorted(CASES),default=96)
    ap.add_argument("--check-only",action="store_true",help="Validate the tables only. Does not render a figure.")
    ap.add_argument("--out",type=Path,default=Path("candidate_case96.pdf"))
    args=ap.parse_args()
    base=args.repo/"paper_followup_20261219"/"tables"
    coords, frames = select(args.case,
        args.repo/"paper_revision_20261115"/"tables"/"retained_measurements_midpoint.csv.gz",
        base/"identity_by_track.csv",base/"followup_neighbors.csv",
        args.repo/"paper_analysis_20260803/snapshot/derived_unknown/unknown_high_confidence_detections_recomputed.csv")
    if args.check_only:
        print(json.dumps(frames,indent=2))
        return
    require(args.l1 is not None, "Supply --l1 or --check-only")
    require(args.out.suffix==".pdf", "Select a PDF output")
    sidecar=args.out.with_suffix(".json")
    require(not args.out.exists() and not sidecar.exists(), "Use a new output path")
    chips = [read_chip(args.l1,coords,j,r) for j,r in enumerate(frames)]
    args.out.parent.mkdir(parents=True,exist_ok=True)
    qa = check_pixels(chips,frames)
    qa["span_min"] = float((Time(frames[-1]["mid_UTC"])-Time(frames[0]["mid_UTC"])).to_value("min"))
    if args.case == 96:
        # Map the entire field linearly using the same sky-relative range in each exposure.
        for chip, row in zip(chips,frames):
            sky = float(np.nanmedian(chip))
            rms = float(1.4826*np.nanmedian(abs(chip-sky)))
            row.update(display_limits=[sky-1.65*rms,sky+3.9*rms],
                       display_sky=sky,display_robust_sigma=rms)
    if args.case == 73:
        hist = sorted([r for r in read_table(base/"archived_shape_by_detection.csv.gz")
                       if r["case_id"]=="73"],key=lambda r:int(r["seq"]))
        require([r["seq"] for r in hist]==["0","1","2"],"Missing PSF records")
        for row,record in zip(frames,hist):
            require(record["decision"]=="pass" and record["psf_status"]=="ok"
                    and record["psf_bad"]=="False", "Invalid PSF assessment")
            row["archived_psf_width_scale"]=float(record["width_scale"])
    draw(chips,frames,args.out)
    sidecar.write_text(json.dumps({"case_id":args.case,"night":CASES[args.case][0],
        "qa":qa,"native_side_pixels":SIDE,"frames":frames},indent=2)+"\n",encoding="utf-8")
    print(args.out,sidecar)

if __name__ == "__main__":
    main()
