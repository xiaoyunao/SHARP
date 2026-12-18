"""Single-object adaptation of GOTTA plot_paper_lightcurves.panel (bf7b2ff)."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from search import fit
from period_core import design

def rank(d):
    d['cv_ratio']=d.cv_conditional_rmse_mag/d.cv_null_rmse_mag
    d['cv_fraction']=d.cv_nights/d.nights
    d['amp_rms']=d.amplitude_mag/d.rms_mag
    d['priority']=(~d.edge & (d.cv_fraction>=.8) & (d.cv_ratio<.8) &
                   (d.delta_bic_null>25) & (d.phase_gap<.2) & (d.amp_rms>3) &
                   (d.aperture_fractional_difference<.35))
    d['score']=((1-d.cv_ratio.clip(0,1))*d.cv_fraction*(1-d.phase_gap)*
                (.7+.3*d.delta_bic_next.clip(0,20)/20)/
                (1+d.aperture_fractional_difference.fillna(1)))
    d=d.sort_values(['priority','score','number'],ascending=[False,False,True]).reset_index(drop=True)
    d['rank']=d.index+1
    d['png']=[f'png/{i:03d}_{n}.png' if i<=100 else '' for i,n in zip(d['rank'],d.number)]
    d['status']=np.where(d.priority,'review_candidate','weak_or_ambiguous')
    return d

def plot(r,d):
    t=d.emit.to_numpy()-d.emit.min()
    night=d.night_id.to_numpy()
    f=24/r.P_h
    result=fit(t,d.mag_aper4.to_numpy(),d.err.to_numpy(),night,f)
    mag=d.mag_aper4.to_numpy()-result.coefficients[np.searchsorted(result.levels,night)]
    err=d.magerr_aper4.to_numpy()
    phase=t*f%1
    grid=np.linspace(0,1,501)
    x,_=design(grid,np.zeros(len(grid)),1.)
    model=x[:,1:]@result.coefficients[-4:]
    np.testing.assert_allclose(np.mean(result.residual**2)**.5,r.rms_mag,rtol=1e-6)
    fig,ax=plt.subplots(figsize=(5.6,4.1))
    fig.subplots_adjust(left=.16,right=.97,bottom=.21,top=.82)
    for j,label in enumerate(result.levels):
        mask=night==label
        color=plt.get_cmap('tab10')(j%10)
        ax.errorbar(phase[mask],mag[mask],yerr=err[mask],fmt='none',ecolor=color,alpha=.45,elinewidth=.55,zorder=1)
        ax.scatter(phase[mask],mag[mask],s=6,color=color,alpha=.82,linewidths=0,zorder=3)
    ax.plot(grid,model,'k-',lw=1.45,zorder=5)
    ax.set_title(f'({r.number}) {r.name}   ·   SHARP\nCandidate P = {r.P_h:.5f} h     2P = {r.double_P_h:.5f} h',fontsize=11.1,pad=6)
    ax.text(.98,.97,'Tentative',transform=ax.transAxes,ha='right',va='top',fontsize=8.2,
            bbox=dict(facecolor='white',alpha=.82,edgecolor='none',pad=1.5),zorder=6)
    low=min(min(mag-err),min(model))
    high=max(max(mag+err),max(model))
    pad=.09*(high-low)
    ax.set_ylim(high+pad,low-pad)
    ax.set_xlim(0,1)
    ax.set_xticks([0,.5,1])
    ax.yaxis.set_major_locator(MaxNLocator(4))
    ax.set_xlabel('Phase',fontsize=12,labelpad=2)
    ax.set_ylabel('Relative magnitude (mag)',fontsize=12,labelpad=2)
    ax.tick_params(labelsize=10.5,length=3,pad=2)
    ax.grid(alpha=.18,lw=.5)
    fig.text(.55,.038,f'{r.points} points   /   {r.nights} nights   /   {r.span_d:.1f} d      RMS {r.rms_mag:.3f} mag',ha='center',fontsize=9)
    fig.savefig(r.png,dpi=400)
    plt.close(fig)

if __name__=='__main__':
    plt.rcParams.update({'font.family':'DejaVu Sans','axes.linewidth':.7,'mathtext.default':'regular'})
    d=rank(pd.read_csv(sys.argv[1]))
    points=pd.read_parquet('points.parquet')
    assert set(d.number.astype(str))==set(points.key) and d.number.is_unique
    Path('png').mkdir(exist_ok=True)
    d.to_csv('periods.csv',index=False,columns=['rank','number','name','status','P_h','double_P_h','alternative_h','png']+
             [k for k in d if k not in ['rank','number','name','status','P_h','double_P_h','alternative_h','png']])
    print(d.priority.sum(),d.head()[['number','P_h','cv_ratio']],flush=True)
    for r in d.head(100).itertuples():
        plot(r,points[points.key==str(r.number)])
