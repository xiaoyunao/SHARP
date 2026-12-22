"""Rank all fits. Rendering is handled by review339/draw.py."""
import sys
import pandas as pd
import numpy as np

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
    d['status']=np.where(d.priority,'review_candidate','weak_or_ambiguous')
    return d

if __name__=='__main__':
    d=rank(pd.read_csv(sys.argv[1]))
    assert d.number.is_unique and len(d)==855
    cols=['rank','number','name','status','P_h','double_P_h','alternative_h']
    d.to_csv('periods.csv',index=False,columns=cols+[k for k in d if k not in cols])
