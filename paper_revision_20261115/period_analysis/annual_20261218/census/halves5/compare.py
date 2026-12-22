"""Run from annual_20261218 with the final GOTTA ZIP path as the sole argument."""
from pathlib import Path
import sys, tempfile, zipfile, hashlib
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parents[2]))
from period_core import fit, refine, design, half_cycle_test, phase_gap

def renderer(folder):
    with zipfile.ZipFile(sys.argv[1]) as archive:
        for name,digest in [('plot_paper_lightcurves','483b56f2c8ddf00668e83a0cc9f4a5243d138307f663af3b0d4335e165119e94'),
                            ('presentation_format','e34c6eb653c1fe1eac128ffe5d4b824bc918feb49b78f7edc738230ee32d23b1')]:
            data=archive.read('lightcurve_revision_20261127/scripts/'+name+'.py')
            assert hashlib.sha256(data).hexdigest()==digest
            (folder/(name+'.py')).write_bytes(data)
    sys.path.insert(0,str(folder))
    import plot_paper_lightcurves as g
    g.ROOT=folder
    return g

def signal(phase,q):
    return design(phase,np.zeros(len(phase)),1,q.order)[0][:,1:]@q.coefficients[-2*q.order:]

def uncertainty(q,t,e,n):
    f=q.frequency
    x=design(t,n,f,q.order)[0]
    a=2*np.pi*t*f
    grad=sum(2*np.pi*t*j*(-u*np.sin(j*a)+v*np.cos(j*a))
             for j,(u,v) in enumerate(q.coefficients[-2*q.order:].reshape(-1,2),1))
    jac=np.column_stack([x,grad])/e[:,None]
    cov=np.linalg.inv(jac.T@jac)*max(1,q.chi2/(len(t)-jac.shape[1]))
    return np.sqrt(cov[-1,-1])*24/f**2

def pair(t,y,e,n,seed,width):
    qs=[]
    for mult in (1,2):
        q,edge=refine(t,y,e,n,seed/mult,width/mult,2*mult)
        assert q is not None
        qs.append(q)
    return qs

def error(q,t,y,e):
    z=y-signal(t*q.frequency%1,q)
    return z-np.average(z,weights=e**-2)

def rms(z):
    return np.sqrt(np.mean(np.square(z)))

def compare(r,d,axes,g):
    t=d.emit.to_numpy()-d.emit.min()
    y,e,n=d.mag_aper4.to_numpy(float),d.err.to_numpy(float),d.night_id.to_numpy()
    f=24/r.P_h
    width=.30/np.ptp(t)
    p,b=pair(t,y,e,n,f,width)
    assert abs(p.frequency-f)*np.ptp(t)<.001
    forced=fit(t,y,e,n,p.frequency/2,4)
    odd=half_cycle_test(t,y,e,n,p.frequency/2)['half_cycle_delta_bic']
    tests=[]
    for label in np.unique(n):
        tr=n!=label
        a,c=pair(t[tr],y[tr],e[tr],n[tr],f,width)
        ep,eb=[error(q,t[~tr],y[~tr],e[~tr]) for q in [a,c]]
        tests.append(dict(number=r.number,night=label,N=len(ep),P_sse=ep@ep,long_sse=eb@eb,
                          delta_bic=a.bic-c.bic,P_h=24/a.frequency,long_h=24/c.frequency))
    nights=pd.DataFrame(tests)
    phase=np.linspace(0,1,1001)
    diff=signal(phase[:500],b)-signal(phase[500:1000],b)
    stats=dict(number=r.number,name=r.name,nights=len(tests),points=len(d),
               exact_double_h=48/p.frequency,forced_delta_bic=p.bic-forced.bic,
               delta_bic=p.bic-b.bic,scaled_fixed_delta_bic=odd,
               half_diff_rms=rms(diff),half_diff_max=np.max(abs(diff)),
               gap_long=phase_gap(t,b.frequency),loo_long_bic_wins=sum(nights.delta_bic>0),
               cv_P=np.sqrt(nights.P_sse.sum()/len(t)),cv_long=np.sqrt(nights.long_sse.sum()/len(t)),
               cv_long_wins=sum(nights.P_sse>nights.long_sse))
    for k in (3,5):
        x,z=pair(t,d['Mag_Aper'+str(k)].to_numpy(float),e,n,f,width)
        stats['delta_bic_aper'+str(k)]=x.bic-z.bic
    bounds=[]
    for ax,q,key,label in zip(axes,[p,b],['P','long'],['P','P_{2}']):
        h=24/q.frequency
        sigma=uncertainty(q,t,e,n)
        mag=y-q.coefficients[np.searchsorted(q.levels,n)]
        curve=signal(phase,q)
        obs=pd.DataFrame(dict(phase=t*q.frequency%1,mag=mag,mag_err=d.magerr_aper4.values,
                              observation_date=n,in_fit=True))
        obs.to_csv(g.ROOT/'pts.csv',index=False)
        pd.DataFrame(dict(phase=phase,model_mag=curve)).to_csv(g.ROOT/'fit.csv',index=False)
        item=pd.Series(dict(number=r.number,name=r.name,points_path='pts.csv',curve_path='fit.csv',
                            period_adopted_h=h,period_err_sigma_h=sigma))
        g.panel(ax,item,main=False)
        ax.title.set_text(ax.title.get_text().replace('P_{rot}',label))
        ax.set_ylabel(r'$\Delta m$ (mag)')
        assert sum(len(c.get_offsets()) for c in ax.collections if type(c).__name__=='PathCollection')==len(d)
        bounds.extend([min(curve.min(),(mag-obs.mag_err).min()),max(curve.max(),(mag+obs.mag_err).max())])
        stats.update({key+'_h':h,key+'_sigma_h':sigma,key+'_rms':rms(q.residual)})
    for ax in axes:
        ax.set_ylim(max(bounds)+.07*np.ptp(bounds),min(bounds)-.23*np.ptp(bounds))
    return stats,nights

if __name__=='__main__':
    points=pd.read_parquet('points.parquet')
    data=pd.read_csv(out.parent/'followup5.csv')
    with tempfile.TemporaryDirectory() as tmp:
        g=renderer(Path(tmp))
        g.plt.rcParams.update({'font.family':'DejaVu Sans','axes.linewidth':.7,'mathtext.default':'regular'})
        fig,axes=g.plt.subplots(5,2,figsize=(7.1,13.4))
        stats,tests=zip(*(compare(r,points[points.key==str(r.number)],ax,g) for r,ax in zip(data.itertuples(),axes)))
        fig.subplots_adjust(left=.122,right=.98,top=.965,bottom=.035,wspace=.46,hspace=.64)
        fig.savefig(out/'P_vs_2P.png',dpi=400,bbox_inches='tight',pad_inches=.09)
        g.plt.close(fig)
    s=pd.DataFrame(stats)
    s.to_csv(out/'comparison.csv',index=False)
    pd.concat(tests).to_csv(out/'night_tests.csv',index=False)
    print(s.set_index('number').T.to_string())
