"""Blind leave-one-night-out searches and equal-capacity symmetry tests."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from search import profile,fit,refine,phase_gap,half_cycle_test
from multiprocessing import Pool
import pandas as pd
import numpy as np
from scipy.signal import find_peaks
from threadpoolctl import threadpool_limits

def run(pair):
    r,d=pair
    t=d.emit.values-d.emit.min()
    y,e,n=d.mag_aper4.values.astype(float),d.err.values.astype(float),d.night_id.values
    f=24/r.P_h
    T=np.ptp(t)
    grid=np.linspace(.2,24,int(np.ceil(23.8*8*T))+1)
    same=family=daily=0
    odd=[]
    for label in np.unique(n):
        tr=n!=label
        a,b,c,l=t[tr],y[tr],e[tr],n[tr]
        pw,_=profile(a,b,c,l,grid)
        idx=find_peaks(pw)[0]
        seeds=grid[idx[np.argsort(-pw[idx])[:4]]]
        fits=[refine(a,b,c,l,x,min(.14/T,x-.2,24-x))[0] for x in seeds]
        best=min((q for q in fits if q),key=lambda q:q.chi2)
        g=best.frequency
        same+=int(abs(g-f)<.25/T)
        family+=int(min(abs(g-x) for x in [f,2*f,f/2])<.25/T)
        daily+=int(abs(abs(g-f)-1)<.25/T)
        odd.append(half_cycle_test(a,b,c,l,f/2)['half_cycle_delta_bic'])
    out=dict(number=r.number,loo_same=same,loo_family=family,loo_daily=daily,
             family_fraction=family/r.nights,odd_positive_fraction=np.mean(np.array(odd)>0))
    for label,x,k in [('half',2*f,2),('base',f,2),('double',f/2,4),('minus_day',f-1,2),('plus_day',f+1,2)]:
        if x<=0:continue
        q,edge=refine(t,y,e,n,x,.15/T,k)
        if q:
            out[label+'_h']=24/q.frequency
            out[label+'_bic']=q.bic
            out[label+'_gap']=phase_gap(t,q.frequency)
    return out

if __name__=='__main__':
    d=pd.read_parquet('points.parquet')
    groups=dict(list(d.groupby('key')))
    data=pd.read_csv('periods.csv').query('priority')
    with threadpool_limits(1),Pool(5) as pool:
        for i,row in enumerate(pool.imap(run,[(r,groups[str(r.number)]) for _,r in data.iterrows()])):
            pd.DataFrame([row]).to_csv('review339/refit.csv',index=False,mode='a' if i else 'w',header=i==0)
            if i%50==0:print(i,flush=True)
