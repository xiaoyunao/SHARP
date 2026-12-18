from pathlib import Path
import pandas as pd
import numpy as np
out=Path('review339')
d=pd.read_csv('periods.csv').query('priority')
for file,how in [('catalogs','inner'),('refit','inner'),('mp3c','left')]:
    d=d.merge(pd.read_csv(out/(file+'.csv')),on='number',how=how,validate='1:1')
assert len(d)==339
d['original91']=d.delta_bic_next>=10
d['original30']=d.original91 & d.sbdb_lookup.eq('unlisted')
d['daily_margin']=d[['minus_day_bic','plus_day_bic']].min(axis=1)-d.base_bic
d['half_margin']=d.half_bic-d.base_bic
d['twofold_alternative']=abs(24/d.alternative_h-12/d.P_h)*d.span_d<.3
d['separated']=d.original91 | d.twofold_alternative
for i,r in d.iterrows():
    refs=[]
    for col in ['survey2026','partial2026','damit_h','lcdb_spinaxis','lcdb_summary','sbdb_period_h','tess2025','ztf_tess2024','lcdb_details','lcdb_ambiguous']:
        for v in str(r[col]).split('|'):
            try:
                if float(v)>0:refs.append((col,float(v)))
            except ValueError:pass
    d.at[i,'has_reference']=bool(refs)
    source,ref=refs[0] if refs else ('none',np.nan)
    d.at[i,'ref_source']=source
    d.at[i,'ref_h']=ref
    ratio=min([1,2,.5],key=lambda v:abs(r.P_h*v/ref-1)) if refs else 1
    diff=abs(r.P_h*ratio/ref-1)
    d.at[i,'reference_fractional_difference']=diff
    d.at[i,'relation']=('P' if ratio==1 else '2P' if ratio==2 else 'P/2') if diff<.01 else ('discordant' if refs else 'unresolved')
    h=r.double_h if ratio==2 and diff<.01 else r.half_h if ratio==.5 and diff<.01 else r.base_h
    d.at[i,'fold_h']=h
    d.at[i,'order']=4 if ratio==2 and diff<.01 else 2
    if refs:
        offset,harmonic,sign=min((abs(24/r.P_h-j*24/ref-sign),j,sign) for j in [1,2] for sign in [-1,1])
        d.at[i,'alias_offset_cpd']=offset
        d.at[i,'alias_harmonic']=harmonic
        d.at[i,'alias_sign']=sign
    quality=(r.family_fraction>=.9 and r.cv_ratio<=.6 and r.aperture_fractional_difference<=.2 and
             r.daily_margin>10 and r.half_margin>10 and r.cv_fraction>=.9)
    role='hold'
    if quality and r.separated:
        if not refs and r.mp3c=='unlisted':
            role='photometric_candidate' if r.original91 else 'check_competing_peaks'
        elif refs and diff>=.01:role='daily_alias_control' if offset*r.span_d<.5 else 'investigate_discrepancy'
        elif refs and diff<.01 and r.delta_bic_odd_at_2P>10 and r.odd_positive_fraction>=.9:role='asymmetry_control'
        elif refs and diff<.01 and r.original91 and r.cv_ratio<=.4 and r.loo_same==r.nights and r.double_gap<.15:
            role='recovery_control'

    d.at[i,'role']=role
d['has_reference']=d.has_reference.astype(bool)
assert d.original30.sum()==30 and d.original91.sum()==91
d.to_csv(out/'audit.csv',index=False)
if (out/'formal_errors.csv').exists():
    d=d.merge(pd.read_csv(out/'formal_errors.csv')[['number','sigma_local_h']],on='number',how='left')
cols=['number','name','role','original30','original91','points','nights','P_h','half_h','double_h','fold_h','ref_h','ref_source','relation','alternative_h','delta_bic_next','loo_same','loo_family','family_fraction','cv_ratio','daily_margin','half_margin','delta_bic_odd_at_2P','aperture_fractional_difference','alias_offset_cpd','alias_harmonic','alias_sign','mp3c_url','damit_url']
if 'sigma_local_h' in d:cols.insert(10,'sigma_local_h')
d['review_order']=d.role.map(dict(photometric_candidate=1,check_competing_peaks=2,asymmetry_control=3,daily_alias_control=4,recovery_control=5))
d[d.role!='hold'].sort_values(['review_order','cv_ratio'])[cols].to_csv(out/'shortlist.csv',index=False)
d[d.original30][cols].to_csv(out/'original30.csv',index=False)
for s in [d[d.original30],d[d.original91],d]:
    print(len(s),s.has_reference.sum(),s.role.value_counts().to_dict(),s.relation.value_counts().to_dict())
print(d[d.role!='hold'].groupby('role').number.apply(list).to_dict())
