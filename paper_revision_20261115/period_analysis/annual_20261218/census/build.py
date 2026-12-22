import sys,zipfile
from pathlib import Path
import pandas as pd
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from render import rank
from search import fit
from period_core import design
C=Path('census')
d=rank(pd.read_csv(C/'fits.csv'))
orig=pd.read_csv('periods.csv')
assert set(d.number)==set(orig.number) and len(d)==855
d=d.merge(orig[['number','sbdb_period_h','retrieved_utc','sbdb_lookup']]).merge(pd.read_csv(C/'refit.csv')).merge(pd.read_csv(C/'catalogs.csv')).merge(pd.read_csv('review339/mp3c.csv'),how='left')
assert len(d)==d.number.nunique()==855 and d.points.sum()==52271
d['mp3c']=d.mp3c.fillna('unchecked')
d['stable']=(d.priority&(d.delta_bic_next>=10)&(d.family_fraction>=.9)&(d.cv_ratio<=.6)&(d.aperture_fractional_difference<=.2)&(d.cv_fraction>=.9)&(d.half_bic-d.base_bic>10)&(d[['minus_day_bic','plus_day_bic']].min(axis=1)-d.base_bic>10))
d['grade']=np.select([d.stable,d.priority],['A','B'],'C')
d['asymmetry']=d.stable&(d.delta_bic_odd_at_2P>10)&(d.odd_positive_fraction>=.9)
cache=Path(sys.argv[1])
z=zipfile.ZipFile(cache/'lcdb.zip')
u={int(l[:7]):l[187:189].strip() for l in z.open('lc_summary_pub.txt').read().decode('latin1').splitlines() if l[:7].strip().isdigit()}
d['LCDB_U']=d.number.map(u)
a=pd.read_csv(sys.argv[2]+'ztf',sep='\t',comment='#',low_memory=False)
for v in ['ProtS','ProtT']:
 d[v]=d.number.map(pd.Series(pd.to_numeric(a[v],errors='coerce').values,index=pd.to_numeric(a.MPC,errors='coerce')).dropna())
pts=dict(list(pd.read_parquet('points.parquet').groupby('key')))
def sig(r):
 g=pts[str(r.number)]
 t=g.emit.values-g.emit.min()
 e=g.err.values.astype(float)
 f=24/r.P_h
 q=fit(t,g.mag_aper4.values.astype(float),e,g.night_id.values,f,2)
 x,_=design(t,g.night_id.values,f,2)
 a=2*np.pi*t*f
 grad=sum(2*np.pi*t*j*(-np.sin(j*a)*u+np.cos(j*a)*v) for j,(u,v) in enumerate(q.coefficients[-4:].reshape(-1,2),1))
 J=np.column_stack([x,grad])/e[:,None]
 if len(t)<=J.shape[1] or np.linalg.matrix_rank(J)<J.shape[1]:return np.nan
 return 24/f**2*np.sqrt(np.linalg.inv(J.T@J)[-1,-1]*max(1,q.chi2/(len(t)-J.shape[1])))
d['sigma_h']=[sig(r) for r in d.itertuples()]
cols='survey2026 damit_h partial2026 lcdb_spinaxis lcdb_summary sbdb_period_h tess2025 ztf_tess2024 lcdb_details lcdb_ambiguous'.split()
def values(v):
 return [float(x) for x in str(v).split('|') if x not in ['entry','nan',''] and float(x)>0]
def match(p,q,tol):
 for k,tag in [(1,'P'),(2,'2P'),(.5,'P/2')]:
  if abs(p*k/q-1)<=tol:return tag
 return 'X'
for i,r in d.iterrows():
 refs=[(c,v) for c in cols for v in values(r[c])]
 d.at[i,'sources']='|'.join(dict.fromkeys(c for c,v in refs))
 d.at[i,'ref_source'],h=refs[0] if refs else ('none',np.nan)
 d.at[i,'ref_h']=h
 d.at[i,'other_ref_disagrees']=any(abs(v/h-1)>.01 for c,v in refs)
 d.at[i,'any_match']=any(match(r.P_h,v,.01)!='X' for c,v in refs)
 for tol,col in [(.01,'relation'),(.03,'relation3')]:
  d.at[i,col]=match(r.P_h,h,tol) if refs else '?'
 if refs:
  d.at[i,'alias_offset_cpd']=min(abs(24/r.P_h-j*24/h-k) for j in [.5,1,2] for k in [-1,1])
d['day_alias']=(d.relation=='X')&(d.alias_offset_cpd*d.span_d<.5)
d['lcdb_relation']=[match(r.P_h,float(r.lcdb_summary),.01) if values(r.lcdb_summary) else '?' for r in d.itertuples()]
d['supported_h']=d.P_h*d.relation.map({'P':1,'P/2':.5,'2P':2}).where(d.stable)
d['consistent_all']=d.supported_h.notna()&d.other_ref_disagrees.eq(False)
d['full_search_repeat']=d.loo_same==d.nights
d=d.sort_values(['grade','number'])
for name,t in [('all855',d),('stable',d[d.stable]),('no_reference',d[d.ref_h.isna()]),('discrepant',d[d.relation=='X'])]:
 t.to_csv(C/(name+'.csv'),index=False)
for g in [d,d[d.priority],d[d.stable],d[d.stable&(d.loo_same==d.nights)]]:
 print(len(g),g.relation.value_counts().to_dict(),g.relation3.value_counts().to_dict(),g.day_alias.sum(),g.any_match.sum())
print(d[d.stable&d.relation.isin(['?','X'])][['number','name','P_h','ref_h','mp3c','day_alias']])
print(d[d.asymmetry][['number','P_h','double_h','ref_h']])
print({c:sum(bool(values(x)) for x in d[c]) for c in cols})
cols='number name points nights span_d P_h sigma_h double_P_h amplitude_mag rms_mag phase_gap delta_bic_next loo_same loo_family odd_positive_fraction supported_h ref_h ref_source relation LCDB_U lcdb_summary other_ref_disagrees full_search_repeat mp3c'.split()
d[d.consistent_all][cols].to_csv(C/'repeat65.csv',index=False)
d[d.stable&d.ref_h.isna()][cols].to_csv(C/'followup5.csv',index=False)
