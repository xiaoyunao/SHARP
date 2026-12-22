"""Run from annual_20261218 with the final GOTTA source ZIP as first argument."""
import sys,tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from compare import out, renderer, fit, signal, uncertainty
sys.path.insert(0,str(out.parents[1]))
from search import profile
from matplotlib.collections import PathCollection,LineCollection
from matplotlib.ticker import MaxNLocator
import matplotlib.dates as dates

stable=out.parent/'stable86'
points=pd.read_parquet('points.parquet')
data=pd.read_csv(stable/'stable86.csv')
five=pd.read_csv(out/'comparison.csv')
groups={int(k):a.sort_values('utc') for k,a in points.groupby('key')}
ink='#193853'
red='#bd4217'
teal='#007972'

def style(ax):
    for spine in ax.spines.values():
        spine.set_linewidth(.9)
    ax.grid(True,alpha=.21,lw=.55)
    ax.tick_params(width=.85,length=3.4)
    ax.set_axisbelow(True)

def panel(g,ax,r,h,k,label,big=False):
    d=groups[r.number]
    t=d.emit.values-d.emit.min()
    y,e,n=d.mag_aper4.values.astype(float),d.err.values.astype(float),d.night_id.values
    q=fit(t,y,e,n,24/h,k)
    sigma=uncertainty(q,t,e,n)
    m=y-q.coefficients[np.searchsorted(q.levels,n)]
    phase=np.linspace(0,1,1001)
    c=signal(phase,q)
    err=d.magerr_aper4.values
    pd.DataFrame(dict(phase=t*q.frequency%1,mag=m,mag_err=err,observation_date=n,in_fit=True)).to_csv(g.ROOT/'p.csv',index=False)
    pd.DataFrame(dict(phase=phase,model_mag=c)).to_csv(g.ROOT/'c.csv',index=False)
    item=pd.Series(dict(number=r.number,name=r.name,points_path='p.csv',curve_path='c.csv',
                        period_adopted_h=h,period_err_sigma_h=sigma))
    g.panel(ax,item,main=False)
    ax.title.set_text(ax.title.get_text().replace('P_{rot}',label))
    ax.title.set_fontsize(12 if big else 10.6)
    ax.set_ylabel(r'$\Delta m$ (mag)')
    ax.lines[-1].set(lw=1.65 if big else 1.45,zorder=2.2)
    count=bars=0
    for col in list(ax.collections):
        if isinstance(col,PathCollection):
            count+=len(col.get_offsets())
            col.set_sizes([22 if big else 14])
            col.set(alpha=.95,edgecolor='white',linewidth=.36,zorder=3)
        elif isinstance(col,LineCollection):
            seg=np.asarray(col.get_segments())
            if not len(seg):continue
            bars+=len(seg)
            col.set(alpha=.84,linewidth=1.08 if big else .93,zorder=2)
            for end in [0,1]:
                ax.plot(*seg[:,end].T,ls='none',marker='_',ms=4.1 if big else 3.3,
                        mew=.92,color=col.get_colors()[0],zorder=2,clip_on=True)
    assert count==bars==len(d)
    style(ax)
    return min(c.min(),(m-err).min()),max(c.max(),(m+err).max()),sigma

def limits(ax,lo,hi):
    ax.set_ylim(hi+.07*(hi-lo),lo-.22*(hi-lo))

def save(fig,path):
    fig.savefig(path,dpi=400,bbox_inches='tight',pad_inches=.095,facecolor='white')
    plt.close(fig)
    print(path.name,flush=True)

def phase_figs(g):
    fig,axes=plt.subplots(5,2,figsize=(7.65,15.4))
    fig.subplots_adjust(left=.11,right=.985,top=.97,bottom=.03,wspace=.405,hspace=.53)
    for r,pair in zip(five.itertuples(),axes):
        left=panel(g,pair[0],r,r.P_h,2,'P',True)
        right=panel(g,pair[1],r,r.long_h,4,'P_{2}',True)
        np.testing.assert_allclose([left[2],right[2]],[r.P_sigma_h,r.long_sigma_h],rtol=1e-6)
        for a in pair:limits(a,min(left[0],right[0]),max(left[1],right[1]))
    save(fig,out/'P_vs_2P.png')
    for name,s in data.groupby('group'):
        rows=int(s.row.max())
        height=2.14*rows
        fig,axes=plt.subplots(rows,4,figsize=(11.85,height))
        fig.subplots_adjust(left=.071,right=.991,bottom=.44/height,top=1-.44/height,wspace=.58,hspace=.69)
        for ax in axes.flat[len(s):]:ax.remove()
        for ax,r in zip(axes.flat,s.itertuples()):
            if r.position==len(s):
                b=ax.get_position()
                ax.set_position([(.071+.991-b.width)/2,b.y0,b.width,b.height])
            lo,hi,sig=panel(g,ax,r,r.fold_h,r.order,'P_{rot}' if r.has_reference else 'P_{phot}')
            np.testing.assert_allclose(sig,r.sigma_fold_h,rtol=1e-6)
            limits(ax,lo,hi)
        save(fig,stable/(name+'.png'))

def spectra():
    fig,axes=plt.subplots(5,2,figsize=(11.5,13.4),gridspec_kw={'width_ratios':[1.7,1]})
    fig.subplots_adjust(wspace=.16,hspace=.68)
    records=[]
    for (a,b),r in zip(axes,five.itertuples()):
        d=groups[r.number]
        t=d.emit.values-d.emit.min()
        y,e,n=d.mag_aper4.values.astype(float),d.err.values.astype(float),d.night_id.values
        f=24/r.P_h
        half=24/r.long_h
        freq=np.unique(np.r_[np.linspace(.2,24,int(np.ceil(23.8*32*np.ptp(t)))+1),f,half])
        power,null=profile(t,y,e,n,freq)
        z=power/null
        assert 0<=z.min() and z.max()<=1.000001 and abs(freq[z.argmax()]-f)*np.ptp(t)<.001
        records.append(pd.DataFrame(dict(number=r.number,cycles_day=freq,power=z)))
        for ax,xlim in [(a,(0,24)),(b,(f-1.38,f+1.38))]:
            ax.plot(freq,z,lw=.86,color=ink)
            style(ax)
            ax.set(xlim=xlim,ylim=(0,1.19),yticks=[0,.25,.5,.75,1])
            ax.axvline(f,ymax=.85,color=red,ls='--',lw=1)
            ax.scatter(f,z[np.searchsorted(freq,f)],s=28,c=red,zorder=5,ec='white',lw=.5)
            ax.set_xlabel(r'Frequency (d$^{-1}$)',labelpad=1)
        a.set_title(f'({r.number}) {r.name}',loc='left',fontsize=12)
        a.set_ylabel(r'$1-\chi^2/\chi^2_{\rm night}$')
        a.set_xticks(np.arange(0,25,3))
        a.axvline(half,ymax=.85,ls='--',lw=1,color=teal)
        a.scatter(half,z[np.searchsorted(freq,half)],s=28,c=teal,zorder=5,ec='white',lw=.5)
        for x,s,col in [(half,'$P_2$',teal),(f,'$P$',red)]:
            a.text(x,1.045,s,ha='center',color=col)
        for offset in [-1,1]:
            b.axvline(f+offset,ymax=.85,color='#687988',ls=':',lw=1.3)
            b.text(f+offset,1.045,rf'$f{offset:+d}$',ha='center',color=ink)
        b.set_title(rf'$f={f:.4f}$ d$^{{-1}}$',fontsize=11)
        b.set_yticklabels([])
    pd.concat(records).to_csv(out/'spectra.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    save(fig,out/'power.png')

def measure(ax,t,d,color,ms):
    ax.errorbar(t,d.mag_aper4,yerr=d.magerr_aper4,fmt='o',ms=ms,color=color,
                mfc=color,mec='white',mew=.5,ecolor=color,elinewidth=1.1,
                capsize=2.2,alpha=.96,zorder=3)
    # Recolor cap edges separately from the white marker outline.
    for line in ax.lines:
        if line.get_marker()=='_':
            line.set_markeredgecolor(line.get_color())
            line.set_markeredgewidth(1)

def timeline():
    fig,axs=plt.subplots(5,1,figsize=(10,12.8))
    fig.subplots_adjust(hspace=.60)
    stored=[]
    for ax,r in zip(axs,five.itertuples()):
        d=groups[r.number].copy()
        d['utc_date']=pd.to_datetime(d.utc,unit='D',origin='1858-11-17')
        d['number']=r.number
        stored.append(d[['number','night_id','utc','utc_date','mag_aper4','magerr_aper4']])
        nights=list(d.groupby('night_id'))
        nr=(len(nights)+3)//4
        detail,sub=plt.subplots(nr,4,figsize=(12.7,2.43*nr+.75),squeeze=False,sharey=True)
        detail.subplots_adjust(top=1-.82/detail.get_figheight(),bottom=.55/detail.get_figheight(),
                               wspace=.135,hspace=.50,left=.065,right=.985)
        title=f'({r.number}) {r.name}'
        detail.suptitle(title+'   /   2026',y=1-.12/detail.get_figheight(),fontsize=14)
        detail.supxlabel('Time of exposure midpoint (UTC)',fontsize=11,y=.06/detail.get_figheight())
        detail.supylabel('White-light magnitude',fontsize=11,x=.008)
        lo=(d.mag_aper4-d.magerr_aper4).min()
        hi=(d.mag_aper4+d.magerr_aper4).max()
        for j,(night,a) in enumerate(nights):
            col=plt.cm.tab10(j%10)
            z=sub.flat[j]
            t=a.utc_date
            measure(ax,t,a,col,5.7)
            measure(z,t,a,col,6)
            style(z)
            z.set_title(f'{str(night)[4:6]}-{str(night)[6:]}',fontsize=11,color=ink,pad=6)
            minutes=(t.max()-t.min()).total_seconds()/60
            step=next(m for m in (15,20,30,45,60,90,120) if minutes/m<4.4)
            unit=str(step)+'min'
            z.set_xticks(pd.date_range(t.min().ceil(unit),t.max().floor(unit),freq=unit))
            z.xaxis.set_major_formatter(dates.DateFormatter('%H:%M'))
            z.tick_params(labelsize=8.5)
            z.margins(x=.12)
            z.set_ylim(hi+.08,lo-.08)
        for z in sub.flat[len(nights):]:z.remove()
        save(detail,out/f'utc_{r.number}.png')
        ax.set_title(title,loc='left',color=ink,fontsize=12)
        ax.set_title(f'{len(d)} points  /  {len(nights)} nights',loc='right',fontsize=10)
        ax.set_ylabel('White light (mag)')
        ax.set_ylim(hi+.08,lo-.08)
        ax.margins(x=.03)
        ax.xaxis.set_major_locator(dates.DayLocator(interval=max(2,round(np.ptp(d.utc.values)/7))))
        ax.xaxis.set_major_formatter(dates.DateFormatter('%b %d'))
        style(ax)
    axs[-1].set_xlabel('Exposure midpoint (UTC, 2026)')
    save(fig,out/'time.png')
    times=pd.concat(stored)
    assert len(times)==339 and times.groupby(['number','night_id']).ngroups==54
    times.to_csv(out/'photometry.csv',index=False)

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as work:
        g=renderer(Path(work))
        plt=g.plt
        plt.rcParams.update({'mathtext.default':'regular','axes.linewidth':.8,'font.family':'DejaVu Sans'})
        if 'time' in sys.argv or len(sys.argv)==2:timeline()
        if 'power' in sys.argv or len(sys.argv)==2:spectra()
        if 'phase' in sys.argv or len(sys.argv)==2:phase_figs(g)
