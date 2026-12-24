"""Run from this directory. Table 4 and the five illustrated light curves, using the stored peaks."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as dates
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator
from period_core import design,fit
from pathlib import Path
out=Path('../manuscript/figures/annual')
plt.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','Liberation Serif','DejaVu Serif'],'font.size':10,'axes.titlesize':11,'axes.labelsize':10,'axes.linewidth':.8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,'legend.frameon':False})
plt.rcdefaults()
plt.rcParams.update({'pdf.fonttype':42,'ps.fonttype':42,'font.family':'DejaVu Sans','font.size':11,'axes.labelsize':11,'axes.titlesize':12,'axes.linewidth':.9,'xtick.labelsize':9.2,'ytick.labelsize':9.2})
ink='#193853'
red='#bd4217'
targets=pd.read_csv('data/illustrated_fits.csv')
p=pd.read_csv('data/illustrated_epochs.csv',float_precision='round_trip')
assert targets.number.tolist()==[80605,104179,159781,190434,194592]
assert len(p)==p.input_row.nunique()==targets.points.sum()
assert p.groupby('number').size().equals(targets.set_index('number').points)
saved=pd.read_csv('data/power.csv.gz')
results=[]
fig,axes=plt.subplots(5,3,figsize=(13.7,12.8),gridspec_kw={'width_ratios':[1,1.13,1.96]})
fig.subplots_adjust(left=.065,right=.993,top=.95,bottom=.043,wspace=.31,hspace=.66)
for i,(r,(a,b,c)) in enumerate(zip(targets.itertuples(),axes)):
    d=p[p.number==r.number].sort_values('utc')
    n=d.night_id.values
    t=d.emit.values-d.emit.min()
    y=d.mag_aper4.values
    e=d.err.values
    q=fit(t,y,e,n,24/r.long_h,4)
    def period_error(q):
        X=design(t,n,q.frequency,q.order)[0]
        g=2*np.pi*t*q.frequency
        grad=sum(2*np.pi*t*j*(-u*np.sin(j*g)+v*np.cos(j*g)) for j,(u,v) in enumerate(q.coefficients[-2*q.order:].reshape(-1,2),1))
        J=np.column_stack([X,grad])/e[:,None]
        return 24/q.frequency**2*np.sqrt(np.linalg.inv(J.T@J)[-1,-1]*max(1,q.chi2/(len(t)-J.shape[1])))
    long_err=period_error(q)
    phot=fit(t,y,e,n,24/r.P_h)
    assert abs(period_error(phot)-r.sigma_h)<2e-7
    results.append(dict(number=r.number,P=r.P_h,sigma=r.sigma_h,Prot_candidate=r.long_h,Prot_sigma=long_err))
    m=y-q.coefficients[np.searchsorted(q.levels,n)]
    ph=(t*q.frequency)%1
    phase=np.linspace(0,1,1001)
    curve=design(phase,np.zeros(len(phase)),1,4)[0][:,1:]@q.coefficients[-8:]
    print(r.number,len(d),np.ptp(curve),np.mean(q.residual**2)**.5)
    a.plot(phase,curve,'k-',lw=1.55,zorder=2)
    err=d.magerr_aper4.values
    utc=pd.to_datetime(d.utc,unit='D',origin='1858-11-17')
    for j,night in enumerate(q.levels):
        use=n==night
        col=plt.cm.tab10(j%10)
        for ax,x,v in [(a,ph,m),(c,utc,y)]:
            ax.errorbar(x[use],v[use],yerr=err[use],fmt='none',ecolor=col,alpha=.86,elinewidth=1.05,capsize=2.05,capthick=.98,zorder=1.8)
            ax.scatter(x[use],v[use],s=22 if ax is a else 25,color=col,alpha=.96,linewidth=.35,edgecolor='white',zorder=3)
    lo,hi=min((m-err).min(),curve.min()),max((m+err).max(),curve.max())
    a.set(xlim=(0,1),xticks=[0,.25,.5,.75,1],ylim=(hi+.07*(hi-lo),lo-.22*(hi-lo)),xlabel='Phase',ylabel=r'$\Delta m$ (mag)')
    a.yaxis.set_major_locator(MaxNLocator(5))
    a.set_title(rf'$P_{{\rm rot,cand}}={r.long_h:.4f}$ h',pad=6)
    a.text(.973,.958,rf'$\sigma_P={long_err:.4f}$ h',transform=a.transAxes,va='top',ha='right',fontsize=10.2)
    f=24/r.P_h
    grid=np.linspace(f-1.38,f+1.38,1401)
    X=design(t,n,f)[0][:,:-4]
    null=np.sum(((y-X@np.linalg.lstsq(X/e[:,None],y/e,rcond=None)[0])/e)**2)
    local=saved[saved.number==r.number]
    np.testing.assert_allclose(grid,local.f)
    power=local.power.to_numpy()
    assert abs(power[700]-(1-phot.chi2/null))<1e-6
    b.plot(grid,power,color=ink,lw=.90)
    b.set(xlim=(f-1.38,f+1.38),ylim=(0,1.185),yticks=[0,.25,.5,.75,1],xlabel=r'Frequency (d$^{-1}$)',ylabel=r'$1-\chi^2/\chi^2_{\rm night}$')
    b.axvline(f,ymax=.85,color=red,ls='--',lw=1)
    b.scatter(f,power[700],s=28,c=red,zorder=5,edgecolor='white',lw=.5)
    for off in [-1,1]:
        b.axvline(f+off,ymax=.85,color='#687988',ls=':',lw=1.25)
        b.text(f+off,1.036,rf'$f{off:+d}$',ha='center',color=ink)
    b.set_title(rf'$f={f:.4f}$ d$^{{-1}}$',pad=6)
    c.set_title(f'({r.number}) {r.name}',loc='left',color=ink,fontsize=11.9,pad=6)
    c.set_title(f'{len(d)} points  /  {r.nights} nights',loc='right',fontsize=10.6,pad=6)
    c.set(ylabel='White light (mag)',ylim=((y+err).max()+.08,(y-err).min()-.08))
    c.margins(x=.035)
    c.xaxis.set_major_locator(dates.DayLocator(interval=max(2,round(np.ptp(d.utc.values)/7))))
    c.xaxis.set_major_formatter(dates.DateFormatter('%b %d'))
    if i==4:c.set_xlabel('Exposure midpoint (UTC, 2026)')
    for ax in [a,b,c]:
        ax.grid(True,alpha=.21,lw=.55)
        ax.tick_params(width=.85,length=3.4,pad=3)
        ax.set_axisbelow(True)
pd.DataFrame(results).to_csv("data/illustrated_periods.csv",index=False)
fig.savefig(out/'figB1_periods.pdf',dpi=400,bbox_inches='tight',pad_inches=.08)

plt.close(fig)
