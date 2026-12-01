"""Inject trails and point-source controls into real calibrated Schmidt stamps."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from analyze import image_sections
from trail import measure, track_template


def main():
    p = argparse.ArgumentParser()
    p.add_argument("inventory", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    frames = json.loads(a.inventory.read_text())["frames"]
    usable = [f for f in frames if f["skyrms"] and f["fwhm_pix"] < 13]
    dim, bright = np.quantile([f["skyrms"] for f in usable], [.15,.85])
    chosen = [min(usable, key=lambda f: abs(f["skyrms"]-v)) for v in (dim,bright)]
    rng = np.random.default_rng(6262)
    cases = []
    for frame in chosen:
        points = [(int(rng.integers(500,frame["nx"]-700)),
                   int(rng.integers(500,frame["ny"]-700))) for _ in range(14)]
        points.sort(key=lambda p: p[1])
        boxes = [(x,y,x+151,y+151) for x,y in points]
        pixels, flags = image_sections(Path(frame["path"]), boxes)
        fwhm = frame["fwhm_pix"]
        sigma = fwhm/2.35482
        for i, box in enumerate(boxes):
            data = pixels[box]
            valid = np.isfinite(data) & (data < (frame["saturate"] or 50000))
            if box in flags:
                valid &= flags[box] == 0
            length_ratio = (2.25,3.0,6.0,12.0)[i%4]
            angle = i * 0.41
            offsets = np.linspace(-.5,.5,5)[:,None] * length_ratio*fwhm * np.array([math.cos(angle),math.sin(angle)])
            center = np.array([75,75])
            center_offset = rng.integers(-2,3,2)
            expected_path = center + offsets
            shifted = center + center_offset
            matrix = np.eye(2)/3.8**2
            blank,_ = measure(data,valid,expected_path,fwhm,matrix,3.8,frame["ccdzp"],
                              gain=frame["gain"],header_sigma=frame["skyrms"])
            cases.append(dict(frame=frame["key"], mask_present=box in flags, mode="blank",
                              length_ratio=length_ratio, result=blank))
            for mode, snr_goal in (("point",15),("trail",8),("trail",14)):
                model,_,_ = track_template(offsets if mode=="trail" else np.zeros_like(offsets),sigma)
                mh,mw = np.array(model.shape)//2
                tx,ty = shifted
                if mh>65 or mw>65:
                    continue
                noise = blank.get("sky_matched_noise_adu", frame["skyrms"])
                flux = snr_goal*noise / np.sqrt(np.sum(model**2))
                image = data.copy()
                spot = image[ty-mh:ty+mh+1,tx-mw:tx+mw+1]
                spot += (flux * model).astype(spot.dtype)
                fit,_ = measure(image,valid,expected_path,fwhm,matrix,3.8,frame["ccdzp"],
                                gain=frame["gain"],header_sigma=frame["skyrms"])
                cases.append(dict(frame=frame["key"], mask_present=box in flags, mode=mode,
                                  length_ratio=length_ratio, injected_snr=snr_goal,
                                  injected_flux=flux, shift=center_offset.tolist(), result=fit))
    a.out.write_text(json.dumps(cases,allow_nan=False))
    for mode, snr in (("blank",None),("point",15),("trail",8),("trail",14)):
        group = [c for c in cases if c["mode"]==mode and c.get("injected_snr")==snr]
        detected = [c for c in group if c["result"]["status"]=="detected"]
        print(mode,snr,len(detected),"/",len(group), "flags",sum(c["mask_present"] for c in group))
        if mode == "trail":
            print("median fitted/injected",np.median([c["result"]["flux_adu"]/c["injected_flux"] for c in detected]))
        elif mode in ("point","blank"):
            assert len(detected) <= 2, "too many controls passed"
    assert sum(c["mode"]=="trail" and c.get("injected_snr")==14 and c["result"]["status"]=="detected"
               for c in cases) >= 15, "pilot injection recovery too low"


if __name__=="__main__":
    main()
