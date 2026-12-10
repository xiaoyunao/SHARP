"""Release the nightly asteroid chain after raw arrivals stop."""
from datetime import datetime, time, timedelta, timezone
import hashlib
import json
from pathlib import Path

from .server_common import TZ, runtime, read_published_plan

RAW_QUIET = timedelta(minutes=5)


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


def watch_start(night, config, deadline):
    published = runtime(config)/'published'/f'{night}.json'
    if not published.exists():
        return deadline
    metadata = json.loads(published.read_text())
    plan = read_published_plan(config, night, metadata)
    return datetime.fromisoformat(plan['end_local']).astimezone(TZ)+RAW_QUIET


def latest_exposure(images):
    from astropy.io import fits

    def order(image):
        path, stat = image
        try:
            header = fits.getheader(path)
            stamp = datetime.fromisoformat(header.get('EXPEND') or header.get('EXPSTA'))
            if stamp.tzinfo is None:
                stamp = stamp.replace(tzinfo=timezone.utc)
            return stamp.timestamp(), path.name
        except (OSError, EOFError, TypeError, ValueError):
            return stat.st_mtime, path.name

    return max(images, key=order)[0].name


def readiness(night, config, now=None):
    """Evaluate a poll using the prior persisted raw snapshot, without writing state."""
    from .server_quality import configured_exclusion

    now = now or datetime.now(TZ)
    result = dict(night=night, ready=False)
    processed = Path(config['processed_root'])/night
    invalid = configured_exclusion(config, night)
    if invalid:
        return {**result, 'status': 'excluded_invalid_night', 'reason': invalid['reason']}
    morning = datetime.strptime(night, '%Y%m%d').date()+timedelta(days=1)
    deadline = datetime.combine(morning, time(9), TZ)
    opens = watch_start(night, config, deadline)
    result.update(watch_from_local=opens.isoformat(), l2_deadline_local=deadline.isoformat())
    if now < opens:
        return {**result, 'status': 'waiting_for_observing_end'}

    # Follow the acquisition pipeline's OBJ/OBJ_*.fits inventory for all programs.
    raw = Path(config.get('raw_root', '/raw1'))/night/'OBJ'
    images = [(p, p.stat()) for p in sorted(raw.glob('OBJ_*.fits')) if science_stem(p) and p.is_file()]
    result['raw_files'] = len(images)
    if not images:
        return {**result, 'status': 'waiting_for_raw_inventory'}

    inventory = [(p.name, st.st_size, st.st_mtime_ns, st.st_ctime_ns) for p, st in images]
    signature = hashlib.sha256(repr(inventory).encode()).hexdigest()
    state = runtime(config)/'l2_watch'/f'{night}.json'
    previous = json.loads(state.read_text()) if state.exists() else {}
    same = previous.get('raw_signature') == signature and previous.get('watch_from_local') == result['watch_from_local']
    quiet_since = datetime.fromisoformat(previous['raw_quiet_since']) if same else now
    result.update(raw_signature=signature, raw_quiet_since=quiet_since.isoformat())
    if now-quiet_since < RAW_QUIET:
        return {**result, 'status': 'waiting_for_raw_quiet'}

    last = previous.get('last_raw') if same else None
    last = last or latest_exposure(images)
    result['last_raw'] = last
    stem = science_stem(Path(last))
    if config.get('require_available_l2'):
        cutoff = now.timestamp()-120
        stable = {science_stem(p) for p in (processed/'L2').glob('*_cat.fits*')
                  if p.is_file() and (st := p.stat()).st_size and st.st_ctime <= cutoff}
        if not stable or not (processed/'L1').is_dir():
            return {**result, 'status': 'waiting_for_stable_l2_and_l1'}
        if night in config.get('processing_backlog_nights', ()):
            missing = {science_stem(path) for path, _ in images} - stable
            if missing:
                return {**result, 'status': 'waiting_for_backlog_l2', 'remaining_l2': len(missing)}
        if now < deadline and stem not in stable:
            return {**result, 'status': 'waiting_for_last_l2'}
    if now >= deadline:
        return {**result, 'ready': True, 'status': 'ready', 'trigger': 'morning_deadline'}
    raw_stat = next(st for p, st in images if p.name == last)
    for suffix in ('_cat.fits.gz', '_cat.fits'):
        catalog = processed/'L2'/(stem+suffix)
        try:
            stat = catalog.stat()
        except FileNotFoundError:
            continue
        if stat.st_size and stat.st_ctime_ns >= raw_stat.st_ctime_ns and catalog.is_file():
            return {**result, 'last_l2': catalog.name, 'ready': True, 'status': 'ready',
                    'trigger': 'last_exposure_l2'}
    return {**result, 'status': 'waiting_for_last_l2'}


def recent_nights(config, now):
    start = config.get('l2_watch_start', '20261118')
    nights = [night for days in range(1, config.get('l2_watch_lookback_days', 3)+1)
              if (night := (now-timedelta(days=days)).strftime('%Y%m%d')) >= start]
    backlog = config.get('processing_backlog_nights', ())
    return list(dict.fromkeys([*nights, *(n for n in backlog if start <= n < now.strftime('%Y%m%d'))]))
