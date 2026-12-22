"""Offline, topocentric comet and natural satellite screening for SHARP."""
from collections import Counter
from datetime import date, datetime
from pathlib import Path
import hashlib

import numpy as np
import astropy.units as u
from astropy.coordinates import EarthLocation, get_body_barycentric, angular_separation
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from scipy.interpolate import CubicSpline

from .geometry import setup_iers
from .satellite_cache import SATELLITES
from .server_common import runtime

MPC_URL = 'https://www.minorplanetcenter.net/iau/Ephemerides/Comets/Soft00Cmt.txt'
SITE = EarthLocation(117.575*u.deg,40.393*u.deg,960*u.m)
K = 0.01720209895  # Gaussian gravitational constant, au and days


def comet_elements(path):
    rows = Path(path).read_text(encoding='latin1').splitlines()
    if len(rows)<500:
        raise ValueError('Truncated MPC comet file')
    names = [r[102:158].strip() for r in rows]
    epochs = [r[81:89].strip() for r in rows]
    elements = np.array([r[14:80].split() for r in rows],float)
    if elements.shape!=(len(rows),8) or not np.isfinite(elements).all() or (elements[:,3]<=0).any():
        raise ValueError('Invalid MPC comet elements')
    year,month,day,q,e,arg,node,inc=elements.T
    tp = np.array([date(int(y),int(m),1).toordinal()-date(1858,11,17).toordinal()
                   for y,m in zip(year,month)])+day-1
    return names,epochs,(tp,q,e,*np.deg2rad([arg,node,inc]))


def orbital_plane(dt,q,e):
    """Perihelion-based Kepler propagation. Accept elliptic, parabolic and hyperbolic orbits."""
    x=np.empty_like(dt);y=np.empty_like(dt)
    for sign in (1,-1):
        pick=(1-e)*sign>0
        ecc=e[pick]
        a=q[pick]/abs(1-ecc)
        mean=dt[:,pick]*K/a**1.5
        if sign==1:
            mean=(mean+np.pi)%(2*np.pi)-np.pi
            lo,hi=-np.pi,np.pi
        else:
            hi=np.arcsinh(abs(mean)/ecc)+2
            lo=-hi
        for _ in range(50):
            anomaly=(lo+hi)/2
            value=(anomaly-ecc*np.sin(anomaly) if sign==1
                   else ecc*np.sinh(anomaly)-anomaly)
            lo,hi=np.where(value<mean,anomaly,lo),np.where(value<mean,hi,anomaly)
        x[:,pick]=a*((np.cos(anomaly)-ecc) if sign==1 else (ecc-np.cosh(anomaly)))
        y[:,pick]=a*np.sqrt(abs(1-ecc**2))*(np.sin(anomaly) if sign==1 else np.sinh(anomaly))
    par=e==1
    d=2*np.sinh(np.arcsinh(1.5*K*dt[:,par]/np.sqrt(2*q[par]**3))/3)
    x[:,par]=q[par]*(1-d*d)
    y[:,par]=2*q[par]*d
    return x,y


def comets(elements,times,kernel):
    tp,q,e,arg,node,inc=elements
    dt=times.tt.mjd[:,None]-tp
    earth=get_body_barycentric('earth',times,ephemeris=str(kernel)).xyz.to_value(u.au)
    sun=get_body_barycentric('sun',times,ephemeris=str(kernel)).xyz.to_value(u.au)
    observer=earth+SITE.get_gcrs_posvel(times)[0].xyz.to_value(u.au)-sun
    eps=np.deg2rad(84381.448/3600)
    light=0
    for _ in range(3):
        x,y=orbital_plane(dt-light,q,e)
        a=x*np.cos(arg)-y*np.sin(arg)
        b=x*np.sin(arg)+y*np.cos(arg)
        xe=a*np.cos(node)-b*np.cos(inc)*np.sin(node)
        ye=a*np.sin(node)+b*np.cos(inc)*np.cos(node)
        ze=b*np.sin(inc)
        X=xe-observer[0,:,None]
        Y=ye*np.cos(eps)-ze*np.sin(eps)-observer[1,:,None]
        Z=ye*np.sin(eps)+ze*np.cos(eps)-observer[2,:,None]
        light=np.sqrt(X*X+Y*Y+Z*Z)/173.14463267424
    return np.rad2deg(np.arctan2(Y,X))%360,np.rad2deg(np.arctan2(Z,np.hypot(X,Y)))


def satellites(path,times):
    with np.load(path,allow_pickle=False) as db:
        start,stop=Time(str(db['start'])).mjd,Time(str(db['stop'])).mjd
        names=[f'{i} {name}' for i,name in zip(db['ids'],db['names'])]
        data=db['values']
        if tuple(db['ids'])!=SATELLITES or data.shape!=(len(SATELLITES),int(stop-start)*48+1,3):
            raise ValueError('Incomplete Horizons satellite grid')
    if times.mjd.min()<start or times.mjd.max()>stop:
        raise ValueError('Satellite coverage expired. No extrapolation allowed.')
    ra,dec=np.deg2rad(data[:,:,:2].T)
    # Interpolate unit vectors so wrap at RA=0 is continuous.
    xyz=np.stack([np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)],axis=-1)
    sample=CubicSpline(np.arange(len(xyz)),xyz)((times.mjd-start)*48)
    return names,np.rad2deg(np.arctan2(sample[:,:,1],sample[:,:,0]))%360,np.rad2deg(np.arcsin(np.clip(sample[:,:,2],-1,1)))


def confirm_matches(result):
    """Confirm repeated associations. An offset comet also has to move coherently."""
    for name in set(result['name']):
        group=np.flatnonzero((result['name']==name)&(result['objID']>=0)&result['current'])
        if len(group)<3:
            continue
        good=group[result['sep_as'][group]<1.5]
        if len(good)>=3:
            result['mask'][good]=True
        if result['kind'][group[0]]!='comet':
            continue
        residual=np.column_stack([result['dra_as'][group],result['ddec_as'][group]])
        consistent=group[np.linalg.norm(residual-np.median(residual,axis=0),axis=1)<1.]
        if len(consistent)<3:
            continue
        times=result['mid_mjd'][consistent]
        first,last=consistent[np.argmin(times)],consistent[np.argmax(times)]
        lon,lat=np.deg2rad([result['ra'][[first,last]],result['dec'][[first,last]]])
        motion=np.rad2deg(angular_separation(lon[0],lat[0],lon[1],lat[1]))*3600
        if motion>5 and (times.max()-times.min())*1440>=10:
            result['mask'][consistent]=True


def screen(night,config,manifest,l4,folder=None):
    cache=Path(folder or runtime(config)/'extra_references')
    setup_iers(Path(config['base'])/'targeted_observing/cache'/config['iers_file'])
    rows=manifest['accepted']
    times=Time([r['mid_mjd'] for r in rows],format='mjd',scale='utc')
    comet_file=cache/'Soft00Cmt.txt';sat_file=cache/'satellites.npz'
    names,epochs,elements=comet_elements(comet_file)
    cra,cdec=comets(elements,times,Path(config['base'])/'known_asteroid/de432s.bsp')
    moons,sra,sdec=satellites(sat_file,times)
    ra=np.hstack([cra,sra]);dec=np.hstack([cdec,sdec])
    if not np.isfinite(ra+dec).all():
        raise ValueError('Invalid supplemental coordinates')
    sky=angular_separation(np.deg2rad([r['ra_deg'] for r in rows])[:,None],
                           np.deg2rad([r['dec_deg'] for r in rows])[:,None],
                           np.deg2rad(ra),np.deg2rad(dec))
    result=Table(names=('source_file','mid_mjd','kind','name','ra','dec','epoch','objID','sep_as','dra_as','ddec_as','current','mask'),
                 dtype=('U128','f8','U10','U80','f8','f8','U10','i8','f8','f8','f8','bool','bool'))
    for i in np.flatnonzero(np.min(sky,axis=1)<np.deg2rad(2.2)):
        row=rows[i]
        with fits.open(row['path'],memmap=False) as hdul:
            cat=hdul[1].data
            ok=(cat['Flag']==0)&np.isfinite(cat['RA_Win'])&np.isfinite(cat['DEC_Win'])
            lon,lat=np.deg2rad(cat['RA_Win'][ok]),np.deg2rad(cat['DEC_Win'][ok])
            ids=cat['objID'][ok]
        for j in np.flatnonzero(sky[i]<np.deg2rad(2.2)):
            is_comet=j<len(names)
            name=names[j] if is_comet else moons[j-len(names)]
            epoch=epochs[j] if is_comet else ''
            sep=np.rad2deg(angular_separation(lon,lat,np.deg2rad(ra[i,j]),np.deg2rad(dec[i,j])))*3600
            close=np.flatnonzero(sep<(5 if is_comet else 1.5))
            obj=-1
            dra=ddec=np.nan
            if len(close)==1:
                k=close[0]
                obj=int(ids[k])
                dra=((np.rad2deg(lon[k])-ra[i,j]+180)%360-180)*3600*np.cos(lat[k])
                ddec=(np.rad2deg(lat[k])-dec[i,j])*3600
            recent=not is_comet or (bool(epoch) and abs(times.mjd[i]-Time(datetime.strptime(epoch,'%Y%m%d')).mjd)<=14)
            result.add_row([row['file'],times.mjd[i],'comet' if is_comet else 'satellite',name,
                            ra[i,j],dec[i,j],epoch,obj,min(sep,default=np.nan),dra,ddec,recent,False])
    confirm_matches(result)
    result.meta['ORIGIN']='MPC Soft00Cmt + JPL Horizons 327'
    result.write(l4/f'{night}_extra_ephemeris.fits',overwrite=True)
    epoch=Counter(epochs).most_common(1)[0][0]
    age=abs(times.mjd-Time(datetime.strptime(epoch,'%Y%m%d')).mjd).max()
    return dict(status='complete' if age<=14 else 'degraded',comets=len(names),satellites=len(moons),exposures=len(rows),cone_rows=len(result),
                mask_rows=int(sum(result['mask'])),comet_epoch=epoch,
                sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [comet_file,sat_file]})
