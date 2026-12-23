"""Reverse-motion diagnostics for pre-GIF screening and legacy packages."""
from collections import defaultdict
from pathlib import Path
import re

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

VERSION = 'reverse-shift-1'
HEADER = 'MJD CRVAL1 CRVAL2 CRPIX1 CRPIX2 CD1_1 CD1_2 CD2_1 CD2_2'.split()
COLUMNS = 'objID X_Win Y_Win RA_Win DEC_Win Mag_PSF Flag'.split()


def field(filename):
    return re.sub(r'_(?:[ugrizwG]_)?\d+_cat\.fits(?:\.gz)?$', '', Path(filename).name)


def fixed_star_pixels(meta, ra, dec):
    """Linear WCS at one fixed sky position. Only differences are used.

    Tangent projection handles the 0/360 seam. Neglected distortion changes
    are checked against measured displacements before trusting a flag.
    """
    a, d = np.deg2rad(meta[:, 1:3]).T
    delta = np.deg2rad(ra) - a
    b = np.deg2rad(dec)
    denom = np.sin(d)*np.sin(b) + np.cos(d)*np.cos(b)*np.cos(delta)
    x = np.cos(b)*np.sin(delta)
    y = np.cos(d)*np.sin(b) - np.sin(d)*np.cos(b)*np.cos(delta)
    uv = np.rad2deg(np.column_stack((x, y)) / denom[:, None])
    cd = meta[:, 5:].reshape(-1, 2, 2)
    return meta[:, 3:5] + np.linalg.solve(cd, uv[..., None])[..., 0]


def rms(x):
    return float(np.sqrt(np.mean(np.sum(x*x, axis=1))))


def check(points, meta, nearby):
    """points and nearby contain frame index followed by COLUMNS.

    Additional detections are selected by brightness and a symmetric CCD
    aperture, never by closeness to the proposed reversed trajectory.
    """
    p = points
    if len(p) < 3 or not np.isfinite(p[:, :7]).all():
        return {'status': 'insufficient'}
    idx = p[:, 0].astype(int)
    if len(set(idx)) != len(idx) or not np.isfinite(meta[idx]).all():
        return {'status': 'insufficient'}
    ref = p[len(p)//2]
    extra = nearby[(nearby[:, 7] == 0) & (abs(nearby[:, 6]-np.median(p[:, 6])) < .9)
                   & ~np.isin(nearby[:, 0], idx)]
    def unique_frames(rows):
        ids, counts = np.unique(rows[:, 0], return_counts=True)
        return rows[np.isin(rows[:, 0], ids[counts == 1])]

    # In crowded fields use the radius yielding more unambiguous epochs.
    # Neither motion nor fit residuals enter this choice.
    narrow = unique_frames(extra[np.linalg.norm(extra[:, 2:4]-ref[2:4], axis=1) <= 45])
    wide = unique_frames(extra)
    extra = narrow if len(narrow) > len(wide) else wide
    extra = extra[np.isfinite(meta[extra[:, 0].astype(int)]).all(axis=1)]
    q = np.vstack((p, extra))
    frames = meta[q[:, 0].astype(int)]
    shift = fixed_star_pixels(frames, *ref[4:6])
    shift -= shift[len(p)//2].copy()
    xy = q[:, 2:4] - ref[2:4]
    sky = q[:, 4:6] - ref[4:6]
    sky[:, 0] = ((sky[:, 0]+180) % 360-180)*np.cos(np.deg2rad(ref[5]))
    sky *= 3600
    cd = frames[:, 5:].reshape(-1, 2, 2)*3600
    closure = np.linalg.norm(sky - np.einsum('nij,nj->ni', cd, xy-shift), axis=1)
    if not np.isfinite(closure).all() or np.max(closure[:len(p)]) > 2:
        return {'status': 'unreliable_wcs'}
    use = closure <= 2
    shift, xy, sky, frames = (v[use] for v in (shift, xy, sky, frames))
    n = len(p)
    a, b = shift-shift.mean(axis=0), xy-xy.mean(axis=0)
    span = np.linalg.norm(np.ptp(shift, axis=0))
    corr = float(np.sum(a*b)/max(np.linalg.norm(a)*np.linalg.norm(b), 1e-12))
    scatter = rms(a+b)
    result = dict(status='insufficient', extra=len(a)-n, correlation=round(corr, 4),
                  span_px=round(float(span), 2), reverse_rms_px=round(scatter, 3))
    result['radius_px'] = 45 if len(narrow) > len(wide) else 55
    result['extra_span_min'] = round(float(np.ptp(frames[n:, 0])*1440), 3) if len(a) > n else 0.
    if span < 5:
        return result
    # A non-unit reflection scale can cause large excursions on long series.
    tolerance = 4.0 if len(a)-n >= 5 and corr < -.96 else 2.5
    limit = max(tolerance, .28*rms(a))
    result['reverse_limit_px'] = round(limit, 3)
    if corr > -.92 or scatter > limit:
        return dict(result, status='no_signature')
    result['status'] = 'possible'
    if len(a)-n < 5:
        return result
    # Test on the original linkage, training only on other exposures.
    t = (frames[:, 0]-frames[0, 0])*1440
    if np.ptp(t[n:]) < 5:
        return result
    def predict(design):
        coef, _, rank, _ = np.linalg.lstsq(design[n:], sky[n:], rcond=None)
        if rank < design.shape[1]:
            return None
        residual = design@coef - sky
        return rms(residual[:n]), rms(residual[n:])
    pt = predict(np.column_stack((a, np.ones(len(a)))))
    lin = predict(np.column_stack((t, np.ones(len(a)))))
    if pt and lin:
        result.update(pointing_arcsec=round(pt[0], 3), linear_arcsec=round(lin[0], 3),
                      pointing_train=round(pt[1], 3), linear_train=round(lin[1], 3))
        if pt[0] <= 2.5 and pt[1] <= 2.5 and lin[0] > 2*pt[0] and lin[1] > max(4, 2*pt[1]):
            result['status'] = 'likely'
    return result


class Night:
    def __init__(self, files, meta, obs):
        self.index = {str(f): i for i, f in enumerate(files)}
        self.meta = meta
        self.groups = {}
        groups = np.array([field(f) for f in files])
        valid = np.isfinite(obs).all(axis=1)
        obs = obs[valid]
        keys = groups[obs[:, 0].astype(int)]
        order = np.argsort(keys, kind='stable')
        names, starts = np.unique(keys[order], return_index=True)
        for key, start, end in zip(names, starts, [*starts[1:], len(order)]):
            sub = obs[order[start:end]]
            self.groups[key] = (sub, cKDTree(sub[:, 2:4]))

    def evaluate(self, names, values):
        key = field(names[0])
        if any(field(f) != key for f in names):
            return {'status': 'mixed_fields'}
        if any(f not in self.index for f in names):
            return {'status': 'missing_frames'}
        try:
            points = np.column_stack(([self.index[f] for f in names], values))
            near = np.empty((0, 8))
            if key in self.groups:
                data, tree = self.groups[key]
                near = data[tree.query_ball_point(points[len(points)//2, 2:4], 55)]
            return check(points, self.meta, near)
        except (ValueError, np.linalg.LinAlgError, FloatingPointError):
            return {'status': 'insufficient'}


def detail_groups(table):
    groups = defaultdict(list)
    for i, key in enumerate(table['trk_sub']):
        groups[str(key)].append(i)
    names = np.asarray(table['catalog_name']).astype(str)
    values = np.column_stack([table[c] for c in COLUMNS])
    for key, ix in groups.items():
        yield key, names[ix], values[ix]


def read_masks(paths):
    """Read one field at a time to bound production memory."""
    files, meta, observations = [], [], []
    for path in paths:
        with fits.open(path, character_as_bytes=True) as hdus:
            header = hdus[1].header
            data = hdus[1].data
            if len(data):
                observations.append(np.column_stack(
                    [np.full(len(data), len(files))] + [data[c] for c in COLUMNS]))
            meta.append([header.get(k, np.nan) for k in HEADER])
            files.append(path.name)
    obs = np.vstack(observations) if observations else np.empty((0, 8))
    return Night(files, np.asarray(meta, float), obs)


def annotate(detail_path, mask_dir):
    """Fail open per field. Return diagnostics only, never filter the catalog."""
    by_field = defaultdict(list)
    with fits.open(detail_path) as hdus:
        for key, names, values in detail_groups(hdus[1].data):
            by_field[field(names[0])].append((key, names, values))
    return evaluate_groups(by_field, sorted(mask_dir.glob('*fits*')))


def evaluate_groups(by_field, paths):
    files = defaultdict(list)
    for path in paths:
        files[field(path.name)].append(path)
    output = {}
    for name, group in by_field.items():
        if not files[name]:
            output.update({key: {'status': 'missing_frames'} for key, _, _ in group})
            continue
        try:
            model = read_masks(files[name])
            for key, names, values in group:
                output[key] = model.evaluate(names, values)
        except Exception as exc:
            # A broken optional input must not block the entire review package.
            output.update({key: {'status': 'unavailable', 'error': str(exc)[:240]}
                           for key, _, _ in group})
    return output
