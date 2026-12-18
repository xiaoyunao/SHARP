"""Use GOTTA's actual panel renderer. Run from annual_20261218."""
import sys,tempfile,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from search import fit
from period_core import design
import numpy as np
import pandas as pd

src=Path(sys.argv[1]).resolve()
raw=(src/'plot_paper_lightcurves.py').read_bytes()
assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='01ae264f4256874eb3b08ef82c1ee0420214e87e'
sys.path.insert(0,str(src))
import plot_paper_lightcurves as gotta
plt=gotta.plt
plt.rcParams.update({'font.family':'DejaVu Sans','axes.linewidth':.7,'mathtext.default':'regular'})
out=Path('review339')
points=pd.read_parquet('points.parquet')
def panel(ax,row,tmp):
    d=points[points.key==str(row.number)]
    t=d.emit.values-d.emit.min()
    y,e,n=d.mag_aper4.values.astype(float),d.err.values.astype(float),d.night_id.values
    h=row.fold_h
    f=24/h
    k=int(row.order)
    r=fit(t,y,e,n,f,k)
    x,_=design(t,n,f,k)
    # Joint linearized frequency and Fourier covariance including night constants.
    a=2*np.pi*t*f
    grad=sum(2*np.pi*t*j*(-np.sin(j*a)*u+np.cos(j*a)*v)
             for j,(u,v) in enumerate(r.coefficients[-2*k:].reshape(-1,2),1))
    J=np.column_stack([x,grad])/e[:,None]
    assert np.linalg.matrix_rank(J)==J.shape[1]
    sigma=24/f**2*np.sqrt(np.linalg.inv(J.T@J)[-1,-1]*max(1,r.chi2/(len(t)-J.shape[1])))
    phase=t*f%1
    m=y-r.coefficients[np.searchsorted(r.levels,n)]
    grid=np.linspace(0,1,1001)
    curve=design(grid,np.zeros(len(grid)),1,k)[0][:,1:]@r.coefficients[-2*k:]
    pd.DataFrame(dict(phase=phase,mag=m,mag_err=d.magerr_aper4.values,observation_date=n,in_fit=True)).to_csv(tmp/'p.csv',index=False)
    pd.DataFrame(dict(phase=grid,model_mag=curve)).to_csv(tmp/'c.csv',index=False)
    item=pd.Series(dict(number=row.number,name=row['name'],points_path='p.csv',curve_path='c.csv',
                        period_adopted_h=h,period_err_low_h=np.nan))
    gotta.panel(ax,item,main=False)
    label='rot' if row.has_reference else 'phot'
    ax.set_title(f'({row.number}) {row["name"]}\n'+rf'$P_{{{label}}}={h:.3f}$ h',fontsize=10.6,pad=5)
    ax.set_ylabel(r'$\Delta m$ (mag)')
    ax.texts[0].set_text(r'$\sigma_P$ '+('< 0.001' if sigma<.001 else f'= {sigma:.3f}')+' h')
    low=min(min(m-d.magerr_aper4.values),curve.min())
    high=max(max(m+d.magerr_aper4.values),curve.max())
    ax.set_ylim(high+.06*(high-low),low-.24*(high-low))
    return sigma

def render():
    data=pd.read_csv(out/'audit.csv').query('original30').copy()
    assert len(data)==30
    with tempfile.TemporaryDirectory() as folder:
        gotta.ROOT=Path(folder)
        for page,chunk in enumerate([data.iloc[:18],data.iloc[18:]],1):
            rows=len(chunk)//3
            fig,axes=plt.subplots(rows,3,figsize=(7.1,10.4 if rows==6 else 6.97))
            for ax,(i,row) in zip(axes.flat,chunk.iterrows()):
                data.loc[i,'sigma_local_h']=panel(ax,row,gotta.ROOT)
            fig.subplots_adjust(left=.12,right=.985,bottom=.04 if rows==6 else .06,top=.96 if rows==6 else .94,wspace=.80,hspace=.92)
            fig.savefig(out/f'folds_{page}.png',dpi=400,bbox_inches='tight',pad_inches=.06)
            plt.close(fig)
    data[['number','fold_h','order','sigma_local_h']].to_csv(out/'formal_errors.csv',index=False)

if __name__=='__main__':render()
