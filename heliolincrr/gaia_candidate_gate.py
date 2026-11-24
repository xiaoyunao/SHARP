"""Identify Gaia sources within a candidate's single-epoch measurements."""
from collections import defaultdict
from pathlib import Path

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
import numpy as np
from scipy.spatial import cKDTree

from heliolincrr.mask_gaia import propagate_gaia_to_epoch


RADIUS_ARCSEC = 3.0
MIN_FRAMES = 2
NSIDE = 32
TILE_MARGIN = np.deg2rad(5 / 60)


def files_for_positions(positions, gaia_dir):
    import healpy as hp

    files = defaultdict(list)
    for index, direction in enumerate(positions.cartesian.xyz.value.T):
        tiles = hp.query_disc(NSIDE, direction, TILE_MARGIN, inclusive=True, nest=False)
        for tile in tiles:
            files[Path(gaia_dir) / f"healpix-{tile:05d}.fits"].append(index)
    return files


def match_tile(path, positions, directions, epochs):
    with fits.open(path) as hdus:
        data = hdus[1].data
        gaia = Table({name: np.asarray(data[name]) for name in ("source_id", "ra", "dec", "pmra", "pmdec")})
    gaia = gaia[np.isfinite(gaia["ra"]) & np.isfinite(gaia["dec"])]
    if not len(gaia):
        return [set() for _ in epochs]
    at_reference = propagate_gaia_to_epoch(gaia, epochs[0])
    motion = np.hypot(gaia["pmra"], gaia["pmdec"])
    finite_motion = motion[np.isfinite(motion)]
    radius = RADIUS_ARCSEC + 0.1
    if len(finite_motion):
        radius += float(finite_motion.max()) / 1000 * np.ptp(epochs.decimalyear)
    chord = 2 * np.sin(np.deg2rad(radius / 3600) / 2)
    nearby = cKDTree(at_reference.cartesian.xyz.value.T).query_ball_point(directions, chord)
    matches = []
    for position, epoch, indices in zip(positions, epochs, nearby):
        stars = gaia[indices]
        if len(stars):
            sep = position.separation(propagate_gaia_to_epoch(stars, epoch))
            matches.append({int(source) for source in stars["source_id"][sep <= RADIUS_ARCSEC * u.arcsec]})
        else:
            matches.append(set())
    return matches


def match_detections(detections, gaia_dir, signature):
    if not detections:
        return {}, []
    keys = list(detections)
    ra, dec, mjd = np.asarray([detections[k] for k in keys]).T
    positions = SkyCoord(ra * u.deg, dec * u.deg)
    epochs = Time(mjd, format="mjd", scale="utc")
    directions = positions.cartesian.xyz.value.T
    sources = [set() for _ in keys]
    inputs = []
    for path, indices in files_for_positions(positions, gaia_dir).items():
        inputs.append(signature(path))
        for index, matches in zip(indices, match_tile(path, positions[indices], directions[indices], epochs[indices])):
            sources[index].update(matches)
    return dict(zip(keys, sources)), inputs
