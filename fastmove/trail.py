"""Measure a predicted moving source directly in the calibrated L1 pixels."""
from __future__ import annotations

import math
from pathlib import Path
import re

from astropy.io import fits
from PIL import Image, ImageDraw, ImageFont
import numpy as np
from scipy.signal import fftconvolve


FWHM_SIGMA = 2.354820045
MIN_SNR = 6.5
MIN_SHAPE_DELTA_CHI2 = 12
MIN_HALF_SNR = 1.75
PIXEL_CUTOUT = 100
DISPLAY_VMIN_SIGMA = -2.5
DISPLAY_VMAX_SIGMA = 5.5
PNG_IMAGE_PIX = 1000
PNG_HEADER_PIX = 151
PNG_FOOTER_PIX = 113
PNG_SIZE = (PNG_IMAGE_PIX, PNG_HEADER_PIX + PNG_IMAGE_PIX + PNG_FOOTER_PIX)
MAX_STAMP = 2500


def track_template(points, sigma):
    """Time-integrate a unit-flux Gaussian PSF over a pixel-space path."""
    steps = np.ceil(np.linalg.norm(np.diff(points, axis=0), axis=1) * 3).astype(int)
    steps = np.maximum(steps, 2)
    extent = np.ceil(np.max(np.abs(points), axis=0) + 4.0 * sigma).astype(int)
    x, y = np.arange(-extent[0], extent[0]+1), np.arange(-extent[1], extent[1]+1)
    first = np.zeros((y.size, x.size))
    second = np.zeros_like(first)
    for index, (start, end, n) in enumerate(zip(points[:-1], points[1:], steps, strict=True)):
        fractions = (np.arange(n) + .5) / n
        sampled = start + fractions[:, None] * (end - start)
        counts = np.zeros_like(first)
        for block in np.array_split(sampled, max(1, math.ceil(len(sampled)/128))):
            gx = np.exp(-.5 * ((x[None, :] - block[:, 0, None]) / sigma)**2)
            gy = np.exp(-.5 * ((y[None, :] - block[:, 1, None]) / sigma)**2)
            counts += gy.T @ gx / n
        if index < len(steps) / 2:
            first += counts
        else:
            second += counts
    first /= first.sum()
    second /= second.sum()
    return (first + second) / 2, first, second


def background_plane(image, good, origin, exclude_radius):
    yy, xx = np.indices(image.shape, dtype=float)
    cx, cy = origin
    off_source = ((xx - cx)**2 + (yy - cy)**2 > exclude_radius**2) & good
    if np.sum(off_source) < 200:
        raise ValueError("insufficient background pixels")
    x = (xx-cx) / max(image.shape)
    y = (yy-cy) / max(image.shape)
    A = np.column_stack((np.ones(np.sum(off_source)), x[off_source], y[off_source]))
    values = image[off_source]
    selection = np.ones(len(values), dtype=bool)
    for _ in range(3):
        fit = np.linalg.lstsq(A[selection], values[selection], rcond=None)[0]
        samples = values - A @ fit
        median = np.median(samples[selection])
        sigma = 1.4826 * np.median(np.abs(samples[selection] - median))
        if not sigma > 0:
            raise ValueError("non-positive background noise")
        selection = np.abs(samples - median) < 3.5 * sigma
    plane = fit[0] + fit[1]*x + fit[2]*y
    return plane, float(sigma)


def sum_with_template(z, w, template):
    numer = fftconvolve(z, template[::-1, ::-1], mode="same")
    denom = fftconvolve(w, (template**2)[::-1, ::-1], mode="same")
    return numer, np.maximum(denom, 0)


def magnitude_at_flux(zp, flux, snr=1):
    if zp is None or zp < 15 or flux <= 0:
        return None
    return float(zp - 2.5 * np.log10(snr * flux))


def measure(image, valid, path, fwhm, inverse_covariance, radius, zero_point,
            gain=None, header_sigma=None):
    ox, oy = np.rint(path[len(path)//2]).astype(int)
    local = path - [ox, oy]
    sigma = fwhm / FWHM_SIGMA
    template, first, second = track_template(local, sigma)
    plane, sky_sigma = background_plane(image, valid, (ox, oy),
        max(12, np.max(np.linalg.norm(local, axis=1)) + radius + 3 * sigma))
    signal = image - plane
    centered = np.where(valid, signal, 0)
    numerator, denominator = sum_with_template(centered, valid.astype(float), template)
    full_denom = float(np.sum(template**2))
    fraction = denominator / full_denom
    scores = np.divide(numerator, np.sqrt(np.maximum(denominator, 1e-24)))
    yy, xx = np.indices(image.shape)
    dx, dy = xx - ox, yy - oy
    ell = (inverse_covariance[0, 0] * dx**2 + 2 * inverse_covariance[0, 1] * dx * dy
           + inverse_covariance[1, 1] * dy**2)
    extent_y, extent_x = np.array(template.shape) // 2
    within = ((xx >= extent_x) & (xx < image.shape[1] - extent_x)
              & (yy >= extent_y) & (yy < image.shape[0] - extent_y))
    permissible = (ell <= 1) & (fraction > .93) & within
    if not np.any(permissible):
        return dict(status="masked_or_outside"), signal
    # Empirical correlation correction from complete, off-source template placements.
    far = ((dx**2 + dy**2 > (radius + 2*fwhm)**2) & (fraction > .98) & within)
    sky_mf = sky_sigma
    if np.sum(far) > 160:
        samples = scores[far]
        empirical = 1.4826 * np.median(np.abs(samples - np.median(samples)))
        sky_mf = max(sky_mf, empirical)
    # Pixel noise dominates; a severely overcleaned patch should not invent depth.
    if header_sigma and header_sigma > 0:
        sky_mf = max(sky_mf, min(header_sigma * .5, sky_sigma * 1.25))
    best_y, best_x = np.unravel_index(np.argmax(np.where(permissible, scores, -np.inf)), image.shape)
    best_dx, best_dy = best_x - ox, best_y - oy
    window = np.s_[best_y-extent_y:best_y+extent_y+1, best_x-extent_x:best_x+extent_x+1]
    z = centered[window].ravel()
    w = valid[window].ravel()
    first_flat, second_flat = first.ravel(), second.ravel()
    pair = np.column_stack((first_flat[w], second_flat[w]))
    normal = pair.T @ pair
    if np.linalg.det(normal) <= 1e-14:
        return dict(status="masked_or_outside"), signal
    covariance = np.linalg.inv(normal)
    halves = (covariance @ pair.T @ z[w]) / (sky_mf * np.sqrt(np.diag(covariance)))
    flux = float(numerator[best_y, best_x] / denominator[best_y, best_x])
    sky_flux_error = float(sky_mf / np.sqrt(denominator[best_y, best_x]))
    source_variance = 0.0
    if gain and gain > 0 and flux > 0:
        unit_values = template.ravel()[w]
        source_variance = flux / gain * np.sum(unit_values**3) / denominator[best_y, best_x]**2
    flux_error = float(np.hypot(sky_flux_error, math.sqrt(source_variance)))
    snr = flux / sky_flux_error

    # Compare with the strongest seeing-sized point along the fitted path.
    delta_from_path_sq = np.full(image.shape, np.inf)
    best_path = path + [best_dx, best_dy]
    for start, end in zip(best_path[:-1], best_path[1:]):
        ux, uy = end - start
        norm2 = ux*ux + uy*uy
        t = np.clip(((xx - start[0])*ux + (yy - start[1])*uy) / max(norm2, 1e-12), 0, 1)
        delta_from_path_sq = np.minimum(delta_from_path_sq,
            (xx - start[0] - t*ux)**2 + (yy - start[1] - t*uy)**2)
    gx = np.arange(-math.ceil(4*sigma), math.ceil(4*sigma)+1)
    psf1d = np.exp(-.5*(gx/sigma)**2)
    psf = np.outer(psf1d, psf1d) / psf1d.sum()**2
    pnum, pdenom = sum_with_template(centered, valid.astype(float), psf)
    psnr = (pnum / np.sqrt(np.maximum(pdenom, 1e-24))) / sky_mf
    on_track = (delta_from_path_sq <= (max(1.5, .6*fwhm))**2) & (pdenom > .9*np.sum(psf**2))
    point_snr = float(max(0, np.max(psnr[on_track], initial=0.0)))
    shape_delta = float(snr*snr - point_snr*point_snr)
    thinness = float(np.max(np.abs(z[w])) / max(1.0, sky_sigma))
    nkeep = int(np.sum(permissible))
    min_snr = max(MIN_SNR, math.sqrt(2 * math.log(max(nkeep, 1) / 1e-8)))
    status = "detected"
    if snr < min_snr:
        status = "low_snr"
    elif shape_delta < MIN_SHAPE_DELTA_CHI2:
        status = "pointlike"
    elif np.min(halves) < MIN_HALF_SNR:
        status = "one_sided"
    pos = [float(path[len(path)//2, 0] + best_dx), float(path[len(path)//2, 1] + best_dy)]
    return dict(status=status, x=pos[0], y=pos[1], x_shift_pix=int(best_dx), y_shift_pix=int(best_dy),
                snr=float(snr), snr_required=float(min_snr), shape_delta_chi2=shape_delta,
                point_snr=point_snr, first_half_snr=float(halves[0]), second_half_snr=float(halves[1]),
                sky_noise_adu=sky_sigma, sky_matched_noise_adu=float(sky_mf),
                local_background_adu=float(plane[best_y, best_x]), flux_adu=flux,
                flux_error_adu=flux_error, background_flux_error_adu=sky_flux_error,
                psf_noise_area_pix=float(1/np.sum(psf**2)), trail_noise_area_pix=1/full_denom,
                trailing_loss_mag=float(1.25*np.log10(np.sum(psf**2)/full_denom)),
                star_limiting_mag_5sigma=magnitude_at_flux(zero_point, sky_mf/np.sqrt(np.sum(psf**2)), 5),
                trail_limiting_mag_5sigma=magnitude_at_flux(zero_point, sky_flux_error, 5),
                trail_limiting_mag_used=magnitude_at_flux(zero_point, sky_flux_error, min_snr),
                mask_weight_fraction=float(fraction[best_y, best_x]), trials=nkeep,
                peak_to_local_noise=thinness, mag=magnitude_at_flux(zero_point, flux, 1),
                mag_error=float(2.5 / math.log(10) * flux_error / flux) if flux > 0 else None), signal


def stamp_geometry(path, radius, fwhm, width, height):
    center = path[len(path)//2]
    padding = max(78, 2*radius + 8*fwhm)
    extent = np.ceil(np.max(np.abs(path - center), axis=0) + padding).astype(int)
    if max(extent) > MAX_STAMP//2:
        return None
    xmin, ymin = np.maximum(0, np.floor(center).astype(int) - extent)
    xmax, ymax = np.minimum((width, height), np.ceil(center).astype(int) + extent + 1)
    if xmax-xmin < 40 or ymax-ymin < 40:
        return None
    return (int(xmin), int(ymin), int(xmax), int(ymax))


def crop(data, cx, cy, size):
    x0, y0 = int(round(cx)) - size//2, int(round(cy)) - size//2
    xa, ya = max(0, x0), max(0, y0)
    xb, yb = min(data.shape[1], x0+size), min(data.shape[0], y0+size)
    result = np.full((size, size), np.nan, dtype=np.float32)
    if xb > xa and yb > ya:
        result[ya-y0:yb-y0, xa-x0:xb-x0] = data[ya:yb, xa:xb]
    return result, x0, y0


def png_font(size):
    paths = (
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
        "/System/Library/Fonts/Supplemental/Arial.ttf",
    )
    for path in paths:
        if Path(path).exists():
            return ImageFont.truetype(path, size)
    return ImageFont.load_default(size=size)


def label_font(label, size, width=950):
    font = png_font(size)
    if font.getlength(label) > width:
        font = png_font(max(12, int(size * width / font.getlength(label))))
    return font


def mpc_value(value):
    if value is None:
        return None
    cleaned = str(value).strip()
    return None if cleaned in {"", "-", "--", "\\N", "null", "n.a."} else cleaned


def asteroid_identification(object_id, full_name, official=None):
    if official and official.get("found") == 1:
        raw_number = mpc_value(official.get("permid"))
        number = int(raw_number) if raw_number and str(raw_number).isdigit() else None
        return dict(mpc_number=number, asteroid_name=mpc_value(official.get("name")),
                    mpc_designation=mpc_value(official.get("unpacked_primary_provisional_designation")),
                    mpc_packed_number=mpc_value(official.get("packed_permid")),
                    mpc_packed_designation=mpc_value(official.get("packed_primary_provisional_designation")),
                    designation_source="MPC Identifier")
    title = (full_name or "").strip()
    numbered_title = re.match(r"^\((\d+)\)\s*|^(\d+)\s+(.+\([^)]*\))$", title)
    value = object_id if object_id.isdecimal() else (
        numbered_title[1] or numbered_title[2] if numbered_title else None)
    number = int(value) if value else None
    if number is not None:
        text = re.sub(r"^\(?" + str(number) + r"\)?\s*", "", title)
        text = re.sub(r"\s*\([^)]*\)\s*$", "", text).strip()
        suffix = re.search(r"\(([^)]*)\)\s*$", title)
        provisional = suffix[1] if suffix and suffix[1] != str(number) else (
            object_id if not object_id.isdecimal() else None)
        name = text or None
    else:
        name, provisional = None, object_id
    return dict(mpc_number=number, asteroid_name=name, mpc_designation=provisional,
                mpc_packed_number=None, mpc_packed_designation=None, designation_source="JPL Horizons")


def cutout_labels(object_id, identity, night, length_px, snr, filename, band, utc_start):
    number = identity["mpc_number"]
    name = identity["asteroid_name"]
    if number is None:
        title = name or identity["mpc_designation"] or object_id
    else:
        title = f"({number}) {name}" if name else f"({number})"
    date = f"{night[:4]}-{night[4:6]}-{night[6:]}"
    metrics = f"{date}     Trail {length_px:.1f} px     S/N {snr:.1f}"
    instant = f"{band or '?'}     {utc_start[:19].replace('T', ' ')} UTC"
    return title, metrics, filename, instant


def render(signal, noise, labels, out):
    # Set the displayed sky from the stamp periphery, then apply one MAD-sigma
    # stretch to every candidate. Bright field stars cannot change the stretch.
    y, x = np.ogrid[:signal.shape[0], :signal.shape[1]]
    cx, cy = (np.array(signal.shape[::-1]) - 1)/2
    peripheral = ((x-cx)**2+(y-cy)**2 > (.27*min(signal.shape))**2) & np.isfinite(signal)
    offset = float(np.median(signal[peripheral])) if np.any(peripheral) else 0.0
    z = (signal[::-1]-offset)/noise
    lo, hi = DISPLAY_VMIN_SIGMA, DISPLAY_VMAX_SIGMA
    gray = np.uint8(255*np.clip((np.nan_to_num(z, nan=lo)-lo)/(hi-lo), 0, 1))
    canvas = Image.new("RGB", PNG_SIZE, (13, 17, 25))
    sky = Image.fromarray(gray).resize((PNG_IMAGE_PIX, PNG_IMAGE_PIX), Image.Resampling.NEAREST)
    draw = ImageDraw.Draw(canvas)
    title, metrics, filename, instant = labels
    draw.text((24, 22), title, font=label_font(title, 54), fill="white", anchor="lt")
    draw.text((26, 97), metrics, font=label_font(metrics, 34), fill="#e2e7ed", anchor="lt")
    canvas.paste(sky, (0, PNG_HEADER_PIX))
    footer = PNG_HEADER_PIX + PNG_IMAGE_PIX
    draw.text((26, footer+20), filename, font=label_font(filename, 35), fill="white", anchor="lt")
    draw.text((26, footer+67), instant, font=label_font(instant, 32), fill="#e2e7ed", anchor="lt")
    tmp = out.with_name(out.stem + ".tmp.png")
    canvas.save(tmp, optimize=True)
    tmp.replace(out)


def cutout(signal, mask, fit, path, wcs, stamp_origin, png_path, fits_path, labels):
    midpoint = [fit["x"], fit["y"]]
    max_span = float(np.max(np.abs(path - path[len(path)//2])))
    size = max(PIXEL_CUTOUT, 2 * math.ceil(max_span + 12))
    filtered = np.where(mask, signal, np.nan)
    pixels, x0, y0 = crop(filtered, *midpoint, size)
    header = wcs.to_header(relax=True)
    header["CRPIX1"] -= x0 + stamp_origin[0]
    header["CRPIX2"] -= y0 + stamp_origin[1]
    header["BUNIT"] = "ADU"
    header["SKYBKG"] = fit["local_background_adu"]
    header["SKYSIG"] = fit["sky_noise_adu"]
    header["TRLSNR"] = fit["snr"]
    header["L1X0"] = x0 + stamp_origin[0]
    header["L1Y0"] = y0 + stamp_origin[1]
    fits.PrimaryHDU(pixels, header).writeto(fits_path, overwrite=True, checksum=True)
    render(pixels, fit["sky_noise_adu"], labels, png_path)
    return size
