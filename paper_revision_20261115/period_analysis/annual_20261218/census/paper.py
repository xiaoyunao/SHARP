from pathlib import Path
import pandas as pd
import numpy as np
p=Path('census')
d=pd.read_csv(p/'all855.csv')
a=d[d.stable]
assert len(a)==86 and a.consistent_all.sum()==65 and a.supported_h.count()==79
assert a[a.relation=='?'].mp3c.eq('unlisted').all()
assert set(a[a.day_alias].number)=={1514,1557}
assert len(d)==855 and d.ref_h.count()==542
assert len(a[a.LCDB_U.isin(['3','3-'])&a.lcdb_relation.isin(['P','2P'])])==31
def row(*args):
 return ' & '.join(map(str,args))+r' \\'+'\n'
s=''
for label,t in [('All fits',d),('Screened',d[d.priority]),('Separated peaks',d[d.priority&(d.delta_bic_next>=10)]),('Stable',a),('Same peak in every trial',a[a.full_search_repeat])]:
 s+=row(label,len(t),t.ref_h.count(),*[sum(t.relation==v) for v in ['P','2P','X','?']])
(p/'counts.tex').write_text(s)
s=''
for r in a[a.relation=='?'].itertuples():
 s+=row(r.number,r.name,r.points,r.nights,f'{r.P_h:.5f}',f'{r.sigma_h:.5f}',f'{2*r.P_h:.5f}',f'{r.amplitude_mag:.2f}',f'{r.loo_same}/{r.nights}')
(p/'new.tex').write_text(s)
source={'survey2026':'F','partial2026':'R','damit_h':'D','lcdb_summary':'L','lcdb_spinaxis':'S','none':'--'}
for f,t in [('stable',a),('other',d[~d.stable])]:
 s=''
 for r in t.itertuples():
  ref='--' if pd.isna(r.ref_h) else f'{r.ref_h:.5f}'
  note=source[r.ref_source]+(r'$^{*}$' if r.other_ref_disagrees else '')
  test=r.relation if not r.day_alias else 'X(d)'
  sig='--' if pd.isna(r.sigma_h) else f'{r.sigma_h:.5f}'
  if sig=='0.00000':sig=r'$<10^{-5}$'
  s+=row(r.number,r.grade,r.points,r.nights,f'{r.span_d:.1f}',f'{r.P_h:.5f}',sig,f'{r.amplitude_mag:.2f}',f'{r.rms_mag:.2f}',f'{r.delta_bic_next:.1f}',f'{r.loo_same}/{r.nights}',ref,note,test)
 (p/(f+'.tex')).write_text(s)
