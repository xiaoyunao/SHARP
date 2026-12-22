"""Conditional half-cycle tests allowing for uncertainty in the residual scale."""
from compare import pair, out, np, pd, fit, design
from scipy.stats import f as fisher

def diagnostic(t,n,y,e,f):
    a,b=pair(t,y,e,n,f,.3/np.ptp(t))
    df=len(t)-len(b.coefficients)-1
    gain=a.chi2-b.chi2
    # Linearize the frequency change around the symmetric model.
    x=design(t,n,a.frequency,2)[0]
    angle=2*np.pi*t*a.frequency
    grad=sum(2*np.pi*t*j*(-u*np.sin(j*angle)+v*np.cos(j*angle))
             for j,(u,v) in enumerate(a.coefficients[-4:].reshape(-1,2),1))
    null=np.column_stack([x,grad])/e[:,None]
    odd=design(t,n,a.frequency/2,4)[0][:,[-8,-7,-4,-3]]/e[:,None]
    q=np.linalg.qr(null)[0]
    odd_q=np.linalg.qr(odd-q@(q.T@odd))[0]
    # Enumerate all independent night signs modulo a global reversal.
    night=np.unique(n,return_inverse=True)[1]
    contributions=(np.eye(night.max()+1)[night]*(a.residual/e)[:,None]).T@odd_q
    signs=1-2*((np.arange(2**night.max())[:,None]>>np.arange(night.max()+1))&1)
    gains=np.sum((signs@contributions)**2,axis=1)
    return dict(delta_bic=a.bic-b.bic,estimated_scale_bic=len(t)*np.log(a.chi2/b.chi2)-4*np.log(len(t)),
                approx_F_p=fisher.sf(gain*df/(4*b.chi2),4,df),
                night_sign_tail=np.mean(gains>=gains[0]-1e-9),sign_patterns=len(gains))

pts=pd.read_parquet('points.parquet')
rows=[]
for r in pd.read_csv(out/'comparison.csv').itertuples():
    d=pts[pts.key==str(r.number)]
    t=d.emit.to_numpy()-d.emit.min()
    n=d.night_id.to_numpy()
    for k in (3,4,5):
        y=d['mag_aper4' if k==4 else f'Mag_Aper{k}'].to_numpy(float)
        for w,e in [('Aper4',d.err.to_numpy(float)),('equal',np.ones(len(d)))]:
            v=diagnostic(t,n,y,e,24/r.P_h)
            if w=='equal':v['delta_bic']=np.nan
            rows.append(dict(number=r.number,aperture=k,weights=w,**v))
s=pd.DataFrame(rows)
s.to_csv(out/'sensitivity.csv',index=False)
print(s[(s.aperture==4)|(s.number==104179)].round(4).to_string(index=False))
d=pts[pts.key=='104179']
t=d.emit.to_numpy()-d.emit.min()
n=d.night_id.to_numpy()
y=d.Mag_Aper5.to_numpy(float)
e=d.err.to_numpy(float)
f=24/pd.read_csv(out/'comparison.csv').set_index('number').loc[104179,'P_h']
rows=[]
for night in np.unique(n):
    keep=n!=night
    a,b=pair(t[keep],y[keep],e[keep],n[keep],f,.3/np.ptp(t))
    rows.append(dict(omitted=night,estimated_scale_bic=keep.sum()*np.log(a.chi2/b.chi2)-4*np.log(keep.sum())))
pd.DataFrame(rows).to_csv(out/'104179_aperture5.csv',index=False)
