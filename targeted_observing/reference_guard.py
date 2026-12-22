"""Daily health checks, independent freshness recovery and offline relay activation."""
import argparse
from collections import Counter
from datetime import datetime, timedelta
import json
from pathlib import Path
import tempfile
import traceback

from .reference_update import IERS_URLS, download, sha, validate_iers
from .server_common import TZ, atomic_write, load_config, lock, runtime, utc_now, write_json


def install(c,source,target,validator):
    validated=validator(source)
    with lock(runtime(c)/'locks/references.lock',blocking=False):
        if target.exists():
            atomic_write(runtime(c)/'extra_references/previous'/target.name,target.read_bytes())
        atomic_write(target,source.read_bytes())
        if sha(source)!=sha(target):
            raise IOError('Reference checksum mismatch')
    return validated


def ensure_iers(c):
    target=Path(c['base'])/'targeted_observing/cache'/c['iers_file']
    try:
        current=validate_iers(target)
    except Exception:
        current=None
    if current and current['prediction_age_days']<=10:
        return current
    try:
        with tempfile.TemporaryDirectory() as tmp:
            source=Path(tmp)/'finals2000A.all'
            download(IERS_URLS,source)
            info=validate_iers(source)
            if info['prediction_age_days']>10:
                raise ValueError('IERS download is not fresh')
            return install(c,source,target,validate_iers)
    except Exception as exc:
        if current is None:
            raise
        return dict(**current,warning=repr(exc))


def validate_comets(path):
    from .extra_ephemeris import comet_elements
    names,epochs,_=comet_elements(path)
    epoch,n=Counter(epochs).most_common(1)[0]
    age=(datetime.now(TZ).date()-datetime.strptime(epoch,'%Y%m%d').date()).days
    if abs(age)>14 or n<.8*len(names) or len(set(names))!=len(names):
        raise ValueError(f'Invalid MPC catalog, dominant epoch {epoch}, count {n}')
    return dict(count=len(names),epoch=epoch,age=age,sha256=sha(path))


def validate_satellites(path):
    from astropy.time import Time
    import numpy as np
    from .extra_ephemeris import satellites
    with np.load(path,allow_pickle=False) as data:
        start,stop=str(data['start']),str(data['stop'])
        if not np.isfinite(data['values'][:,:,:2]).all():
            raise ValueError('Non-finite satellite positions')
    names,_,_=satellites(path,Time([datetime.now(TZ)]))
    days=(datetime.fromisoformat(stop).date()-datetime.now(TZ).date()).days
    return dict(count=len(names),start=start,stop=stop,days_left=days,sha256=sha(path))


def refresh(c,kind,bundle=None):
    from .extra_ephemeris import MPC_URL
    from .satellite_cache import build
    root=runtime(c)/'extra_references'
    root.mkdir(parents=True,exist_ok=True)
    comet=kind=='comets'
    validator=validate_comets if comet else validate_satellites
    target=root/('Soft00Cmt.txt' if comet else 'satellites.npz')
    try:
        old=validator(target)
    except Exception:
        old=None
    if bundle:
        source=Path(bundle)/target.name
        if not source.is_file():
            if old:return old
            raise FileNotFoundError(source)
    elif old and (old['age']<=3 if comet else old['days_left']>=21):
        return old
    try:
        if not bundle:
            if comet:
                source=root/'Soft00Cmt.download'
                download([MPC_URL],source)
            else:
                today=datetime.now(TZ).date()
                start=today-timedelta(days=today.weekday()+14)
                work=root/('grid_'+start.isoformat())
                build(work,start,start+timedelta(days=70))
                source=work/target.name
        check=validator(source)
        if not comet and check['days_left']<21:
            raise ValueError('New satellite grid too short')
        if old and (check['epoch']<old['epoch'] if comet else check['stop']<old['stop']):
            raise ValueError('Refusing older reference')
        if old and check['sha256']==old['sha256']:return old
        return install(c,source,target,validator)
    except Exception as exc:
        if old and not bundle:
            return dict(**old,warning=repr(exc))
        raise


def smoke(c):
    import astropy,matplotlib
    from aleph.Query import Query
    from known_asteroid.field_angles import bind_field_angles
    from .server_publish import render_revision
    from .geometry import setup_iers
    from astropy.coordinates import SkyCoord,EarthLocation
    from astropy.time import Time
    from astropy import units as u
    setup_iers(Path(c['base'])/'targeted_observing/cache'/c['iers_file'])
    with tempfile.TemporaryDirectory() as folder:
        folder=Path(folder)
        sample=folder/'probe.dat'
        sample.write_text(' 32309 2000 QN32          L.H. Wasserman  13.62  0.15                    0   0   0   0   0   0 12166 3411 20261226  86.170040   7.913930 356.979676 15.079268 0.11038805   2.59340679 20260605 2.1E-02  6.3E-05 20261220 2.1E-02 20270106 2.9E-02 20341126 2.9E-02 20341126\n')
        q=Query(service='Lowell',filename=str(sample),open_db=False)
        bind_field_angles(q)
        tab=q.query_mixed_cat(field_center=SkyCoord(120.29561243,44.89762702,unit='deg'),
            radius=2.1406*u.deg,confidence_radius=2.6406*u.deg,
            epoch=Time(61394.78512633681,format='mjd'),njobs=1,
            observer=EarthLocation(117.575*u.deg,40.393*u.deg,960*u.m))
        if tab is None or len(tab)!=1 or int(tab[0]['number'])!=32309:
            raise ValueError('32309 missing from edge-of-field regression')
        delta=SkyCoord(tab['ra'],tab['dec']).separation(SkyCoord(118.538913244,43.663076134,unit='deg')).arcsec[0]
        if not delta<1:
            raise ValueError('32309 differs from JPL by over 1 arcsec')
        last=max((runtime(c)/'published').glob('20??????.json'))
        revision=Path(json.loads(last.read_text())['revision'])
        atomic_write(folder/'plan.json',(revision/'plan.json').read_bytes())
        visual,error=render_revision(folder)
        if error:raise RuntimeError(error)
        return dict(astropy=astropy.__version__,matplotlib=matplotlib.__version__,
                    edge_error_arcsec=float(delta),plot_cycles=len(visual['cycle_pngs']))


def recent_screening(c):
    problems={}
    for path in sorted((runtime(c)/'processing').glob('20??????.json'))[-3:]:
        state=json.loads(path.read_text())
        extra=state.get('extra_ephemeris')
        if extra and extra.get('status')!='complete':
            problems[path.stem]=extra
        if state.get('status')=='failed':
            problems[path.stem]=state.get('error','failed')
    if problems:
        raise RuntimeError(f'Nightly screening requires review: {problems}')
    return 'ok'


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--bundle',type=Path)
    parser.add_argument('--check',action='store_true')
    parser.add_argument('--plots-only',action='store_true')
    args=parser.parse_args()
    c=load_config()
    if args.plots_only:
        night=datetime.now(TZ).strftime('%Y%m%d')
        meta=runtime(c)/'published'/f'{night}.json'
        if meta.exists() and json.loads(meta.read_text()).get('plots',{}).get('status')=='retry_required':
            from .server_publish import retry_plots
            retry_plots(c,night)
        return
    root=runtime(c)/'extra_references'
    with lock(runtime(c)/'locks/reference_guard.lock',blocking=False):
        status=dict(at=utc_now(),errors={})
        checks={'iers':lambda: validate_iers(Path(c['base'])/'targeted_observing/cache'/c['iers_file']) if args.check else ensure_iers(c),
                'smoke':lambda:smoke(c),
                'recent_screening':lambda:recent_screening(c),
                'comets':lambda:validate_comets(root/'Soft00Cmt.txt') if args.check else refresh(c,'comets',args.bundle),
                'satellites':lambda:validate_satellites(root/'satellites.npz') if args.check else refresh(c,'satellites',args.bundle)}
        for name,check in checks.items():
            try:
                status[name]=check()
                if 'warning' in status[name]:status['errors'][name]=status[name]['warning']
            except Exception as exc:
                status['errors'][name]=repr(exc)
                traceback.print_exc()
            write_json(root/'health.json',status)
        print(json.dumps(status,indent=2))
        if status['errors']:raise SystemExit(1)


if __name__=='__main__':
    main()
