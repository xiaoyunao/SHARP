import sys
import pandas as pd
import numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from pathlib import Path

root=Path('../..')
d=pd.read_parquet(root/'inputs/known_matched.parquet')
d['input_row']=np.arange(len(d))
d['night']=d.night.astype(str)
d['objID']=pd.to_numeric(d.obj_id)
s=pd.read_parquet(sys.argv[1])
keys=['night','source_file','objID']
assert len(s)==len(d)==825431
s['ambiguous']=s.duplicated(keys,keep=False)
d=d.merge(s.drop_duplicates(keys),on=keys,validate='m:1')
assert len(d)==825431 and np.allclose(d.mag_aper4,d.Mag_Aper4,equal_nan=True) and (d.Flag==d.flag).all()
l=pd.read_csv(root/'tables/exposure_ledger.csv.gz',usecols=['night','file_name','quality','noon_night','mid_utc','ccd_zeropoint_rms'],dtype={'night':str})
l=l[l.quality].copy()
l['utc']=Time(pd.to_datetime(l.mid_utc,format='ISO8601',utc=True).dt.tz_localize(None).to_numpy()).mjd
d['file_name']=d.source_file.str.replace(r'_cat\.fits(?:\.gz)?$','.fits',regex=True)
d=d.merge(l,on=['night','file_name'],validate='m:1')
assert len(d)==797887
d['key']=d.asteroid_number.fillna('S'+d.asteroid_name.str.strip())
d=d[~d.ambiguous & ~d.duplicated(['key','utc'],keep=False) & (d.Flag==0) & (d.fluxerr_aper4>0) & (d.flux_aper4>=10*d.fluxerr_aper4) & d.mag_aper4.between(9.5,22) & d.magerr_aper4.between(0,.15,inclusive='right') & d.ccd_zeropoint_rms.between(.001,.1)].copy()
print('pre ISO',len(d))
d=d[(d.Flag_ISO==0)&(d.Flag_ISO_Num==0)].copy()
print('post ISO',len(d))
d['night_id']=d.noon_night.astype(int)
d=d[d.groupby(['key','night_id']).utc.transform('size')>=3]
g=d.groupby('key').utc
d=d[(g.transform('size')>=40)&(d.groupby('key').night_id.transform('nunique')>=4)].sort_values(['key','utc']).copy()
print(len(d),d.key.nunique(),d.key.str.startswith('S').sum())
o=pd.read_csv(root/'inputs/annual_used_orbit_elements.csv.gz')
o['key']=o.num.fillna(0).astype(int).astype(str).where(o.num.gt(0),'S'+o.name.str.strip())
d=d.merge(o[['key','a','e','incl','M_epoch','Arg_Peri','Node','n']],on='key',how='left',validate='m:1')
assert d.a.notna().all()
times,ix=np.unique(d.utc,return_inverse=True)
t=Time(times,format='mjd',scale='utc')
earth=(get_body_barycentric('earth',t)-get_body_barycentric('sun',t)).xyz.value[:,ix]
days=t.tdb.mjd[ix]-Time('2026-03-01',scale='tdb').mjd
a,e,i,M,w,node,n=d[['a','e','incl','M_epoch','Arg_Peri','Node','n']].values.T
i,w,node=np.deg2rad([i,w,node])
c,s=np.cos,np.sin
eps=np.deg2rad(23.4392911)
lt=0
for _ in range(3):
    m=np.deg2rad(M+n*(days-lt))
    E=m.copy()
    for j in range(10):
        E-=(E-e*s(E)-m)/(1-e*c(E))
    x,y=a*(c(E)-e),a*np.sqrt(1-e**2)*s(E)
    u,v=x*c(w)-y*s(w),x*s(w)+y*c(w)
    X,Y,Z=u*c(node)-v*c(i)*s(node),u*s(node)+v*c(i)*c(node),v*s(i)
    vec=np.array([X,Y*c(eps)-Z*s(eps),Y*s(eps)+Z*c(eps)])-earth
    dist=np.linalg.norm(vec,axis=0)
    lt=dist*499.004784/86400
d['emit']=t.tdb.mjd[ix]-lt
d['light_seconds']=lt*86400
d['err']=np.hypot(d.magerr_aper4,.03)
d[['key','asteroid_name','night_id','utc','emit','light_seconds','mag_aper4','magerr_aper4','err','Mag_Aper3','Mag_Aper5','input_row','Flag','Flag_ISO','Flag_ISO_Num']].to_parquet('points.parquet',index=False)
