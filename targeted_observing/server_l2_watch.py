"""Readiness of a completed observing night's raw images and L2 catalogs."""
from datetime import datetime, timedelta
import json
from pathlib import Path

from .server_common import TZ, runtime


def science_stem(path):
    name = path.name
    for suffix in ('.fits.gz', '.fits'):
        if name.endswith(suffix):
            name = name[:-len(suffix)]
            break
    else:
        return None
    lower = name.lower()
    # The acquisition pipeline ingests OBJ_*.fits and leaves test exposures unprocessed.
    if lower == 'obj_start' or lower.startswith(('obj_start_', 'test_')):
        return None
    if any(token in lower for token in ('focus', 'bias', 'dark', 'flat', 'calib')):
        return None
    return name.removesuffix('_cat')


def night_finished(night, config, now):
    published = runtime(config)/'published'/f'{night}.json'
    if published.exists():
        metadata = json.loads(published.read_text())
        plan = json.loads((Path(metadata['revision'])/'plan.json').read_text())
        return now >= datetime.fromisoformat(plan['end_local']).astimezone(TZ)
    # No v2 plan: wait for morning civil twilight, rather than treating a
    # quiet gap between exposures during the night as completion.
    morning = datetime.strptime(night, '%Y%m%d').date()+timedelta(days=1)
    if now.date() != morning:
        return now.date() > morning
    import astropy.units as u
    from astropy.coordinates import AltAz, get_sun
    from astropy.time import Time
    from .geometry import setup_iers, site
    from .server_common import BASE
    defaults = json.loads((BASE/'defaults.json').read_text())
    setup_iers(BASE/'cache'/config['iers_file'])
    frame = AltAz(obstime=Time(now), location=site(defaults), pressure=0*u.hPa)
    return bool(get_sun(Time(now)).transform_to(frame).alt.deg >= -6)


def readiness(night, config, now=None):
    from .server_quality import exclusion
    invalid = exclusion(config['processed_root'], night)
    if invalid:
        return dict(night=night, ready=False, status='excluded_invalid_night', reason=invalid['reason'])
    now = now or datetime.now(TZ)
    result = dict(night=night, ready=False)
    if not night_finished(night, config, now):
        return {**result, 'status': 'waiting_for_observing_end'}
    l2 = Path(config['processed_root'])/night/'L2'
    raw = Path(config.get('raw_root', '/raw1'))/night/'OBJ'
    catalogs = [p for p in l2.iterdir() if p.is_file() and science_stem(p)] if l2.is_dir() else []
    # Match main_smt_daily.py's OBJ/OBJ_*.fits input inventory, then exclude
    # start, focus and calibration frames from the asteroid readiness check.
    images = [p for p in sorted(raw.glob('OBJ_*.fits')) if p.is_file() and science_stem(p)]
    by_stem = {}
    for p in catalogs:
        by_stem.setdefault(science_stem(p), []).append(p)
    missing, stale = [], []
    for p in images:
        matches = by_stem.get(science_stem(p), [])
        if not matches:
            missing.append(p.name)
        elif max(q.stat().st_ctime_ns for q in matches) < p.stat().st_ctime_ns:
            stale.append(p.name)
    result.update(raw_files=len(images), l2_files=len(catalogs), missing_l2=missing, stale_l2=stale)
    if images or catalogs:
        stats = [p.stat() for p in images+catalogs]
        latest = max(max(st.st_mtime, st.st_ctime) for st in stats)
        result['last_change_local'] = datetime.fromtimestamp(latest, TZ).isoformat()
    if not catalogs:
        return {**result, 'status': 'no_l2'}
    if not images:
        return {**result, 'status': 'waiting_for_raw_inventory'}
    if missing or stale:
        return {**result, 'status': 'waiting_for_l2_completion'}
    if now.timestamp()-latest < config.get('l2_stable_s', 120):
        return {**result, 'status': 'waiting_for_stable_input'}
    return {**result, 'ready': True, 'status': 'ready'}


def recent_nights(config, now):
    start = config.get('l2_watch_start', '20261118')
    return [night for days in range(1, config.get('l2_watch_lookback_days', 3)+1)
            if (night := (now-timedelta(days=days)).strftime('%Y%m%d')) >= start]


def nights_to_watch(config, now):
    nights = set(recent_nights(config, now))
    today = now.strftime('%Y%m%d')
    start = config.get('l2_watch_start', '20261118')
    for path in (runtime(config)/'l2_watch').glob('*.json'):
        night = path.stem
        if len(night) != 8 or not night.isdigit() or not start <= night < today or night in nights:
            continue
        try:
            state = json.loads(path.read_text())
        except (FileNotFoundError, json.JSONDecodeError):
            nights.add(night)
            continue
        # Older watcher records lack pending and can omit counts for no_l2.
        pending = state.get('pending', bool(state.get('raw_files')) or
                            state.get('status') in ('no_l2', 'waiting_for_raw_inventory'))
        if pending:
            nights.add(night)
    return sorted(nights, reverse=True)


def record_watch(config, value, now, processing_status=None):
    from .server_common import write_json

    night = value['night']
    directory = runtime(config)
    state_path = directory/'l2_watch'/f'{night}.json'
    try:
        prior = json.loads(state_path.read_text())
    except (FileNotFoundError, json.JSONDecodeError):
        prior = {}
    has_inputs = bool(value.get('raw_files')) or value['status'] == 'waiting_for_raw_inventory'
    if value['status'] == 'no_l2' and not has_inputs:
        has_inputs = prior.get('pending', bool(prior.get('raw_files')))
        if has_inputs and prior.get('last_change_local'):
            value = {**value, 'last_change_local': prior['last_change_local']}
    pending = has_inputs and processing_status != 'complete'
    checked_at = now.isoformat(timespec='seconds')
    waiting = pending and not value['ready'] and value['status'] != 'waiting_for_stable_input'
    wait_since = prior.get('l2_wait_since') if waiting else None
    if waiting and not wait_since:
        # Seed a pre-upgrade wait from the last file change in the old status.
        wait_since = prior.get('last_change_local') if 'pending' not in prior else None
        wait_since = wait_since or checked_at
    write_json(state_path,
               dict(**value, processing_status=processing_status, pending=pending, checked_at=checked_at,
                    l2_wait_since=wait_since))

    reason = None
    if processing_status in ('needs_attention_after_three_attempts', 'no_valid_science_inputs', 'enqueue_error'):
        reason = processing_status
    elif wait_since:
        if (now-datetime.fromisoformat(wait_since)).total_seconds() >= config.get('l2_alert_after_s', 1800):
            reason = value['status']

    alert_path = directory/'l2_watch_alerts'/f'{night}.json'
    previous = json.loads(alert_path.read_text()) if alert_path.exists() else {}
    if reason:
        alert = dict(night=night, reason=reason, raw_files=value['raw_files'], l2_files=value['l2_files'],
                     missing_l2=value['missing_l2'], stale_l2=value['stale_l2'], active=True)
        if any(previous.get(key) != item for key, item in alert.items()):
            write_json(alert_path, dict(**alert, raised_at=checked_at))
            print('SHARP L2 watch alert '+json.dumps(alert), flush=True)
    elif previous.get('active'):
        write_json(alert_path, {**previous, 'active': False, 'resolved_at': checked_at})
