import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import numpy as np
import pandas as pd
from period_core import fit,refine,phase_gap,half_cycle_test,held_night_test
from scipy.signal import find_peaks
from multiprocessing import Pool

def profile(t,y,e,night,f):
    # Weighted projection of both the signal and every harmonic off nightly means.
    w=e**-2
    B=np.eye(len(np.unique(night)))[np.unique(night,return_inverse=True)[1]]
    proj=(B*w[:,None])/(w@B)
    z=(y-B@(y@proj))/e
    power=[]
    for block in np.array_split(f,1+len(f)//512):
        a=block[:,None]*t*2*np.pi
        c,s=np.cos(a),np.sin(a)
        X=np.stack([c,s,c*c-s*s,2*c*s],axis=1)
        X=(X-(X@proj)@B.T)/e
        b=(X@z)[...,None]
        A=X@X.swapaxes(1,2)
        coeff=np.linalg.solve(A+1e-10*np.eye(4),b)
        power.extend((b*coeff).sum(axis=(1,2)))
    return np.array(power),z@z

def solve(pair):
    key,d=pair
    t=d.emit.values-d.emit.min()
    y,e,n=d.mag_aper4.values.astype(float),d.err.values.astype(float),d.night_id.values
    T=np.ptp(t)
    grid=np.linspace(.2,24,int(np.ceil(23.8*8*T))+1)
    power,null=profile(t,y,e,n,grid)
    peaks=find_peaks(power)[0]
    top=peaks[np.argsort(-power[peaks])[:12]]
    seeds=list(grid[top])+[.2,24.]
    for x in grid[top[:2]]:
        seeds.extend([x/2,x*2,x-1,x+1])
    fits=[]
    for x in seeds:
        if not .2<=x<=24: continue
        width=min(.16/T,x-.2,24-x)
        r,edge=refine(t,y,e,n,x,width) if width else (fit(t,y,e,n,x),True)
        if r is not None: fits.append((r.bic,r,edge))
    fits.sort(key=lambda v:v[0])
    _,r,edge=fits[0]
    f=r.frequency
    second=next(q for _,q,_ in fits if abs(q.frequency-f)>.3/T)
    cv=held_night_test(t,y,e,n,f,.25/T)
    phase=2*np.pi*np.linspace(0,1,1001)
    model=np.array([np.cos(phase),np.sin(phase),np.cos(2*phase),np.sin(2*phase)]).T@r.coefficients[-4:]
    odd=half_cycle_test(t,y,e,n,f/2)
    ap=[]
    for col in ['Mag_Aper3','Mag_Aper5']:
        v=d[col].values
        if np.isfinite(v).all() and np.all((v>8)&(v<24)):
            q=fit(t,v,e,n,f)
            ap.append(np.linalg.norm(q.coefficients[-4:]-r.coefficients[-4:])/np.linalg.norm(r.coefficients[-4:]))
    return dict(number=key,name=d.asteroid_name.iloc[0],points=len(t),nights=len(r.levels),span_d=T,
                P_h=24/f,double_P_h=48/f,alternative_h=24/second.frequency,delta_bic_next=second.bic-r.bic,
                delta_bic_null=null-r.chi2-5*np.log(len(t)),phase_gap=phase_gap(t,f),edge=edge,
                rms_mag=np.mean(r.residual**2)**.5,amplitude_mag=np.ptp(model),chi2_red=r.chi2/(len(t)-len(r.coefficients)-1),
                aperture_fractional_difference=max(ap) if len(ap)==2 else np.nan,
                **cv,delta_bic_odd_at_2P=odd['half_cycle_delta_bic'],double_status=odd['half_cycle_status'])

if __name__=='__main__':
    data=pd.read_parquet('points.parquet')
    groups=list(data.groupby('key'))
    if '--check' in sys.argv:
        d=groups[0][1]
        t=d.emit.values-d.emit.min()
        y,e,n=d.mag_aper4.values.astype(float),d.err.values.astype(float),d.night_id.values
        f=np.array([.4,2.22,5.78,22.1])
        p,null=profile(t,y,e,n,f)
        np.testing.assert_allclose(null-p,[fit(t,y,e,n,x).chi2 for x in f],rtol=1e-7)
        print(solve(groups[0]))
    else:
        with Pool(4) as pool:
            for j,row in enumerate(pool.imap(solve,groups)):
                pd.DataFrame([row]).to_csv('fits.csv',mode='a' if j else 'w',header=j==0,index=False)
                if j%100==0: print(j,flush=True)
