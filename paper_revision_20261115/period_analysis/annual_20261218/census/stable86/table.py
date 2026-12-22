"""Produce a stand-alone stable table in panel order."""
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
data=pd.read_csv(root/'stable86.csv')
src={'survey2026':'F','partial2026':'R','damit_h':'D','lcdb_summary':'L','none':'--'}
assert len(data)==data.number.nunique()==86 and data.consistent_all.sum()==65
assert data.group.value_counts().to_dict()=={'reference81':81,'candidates5':5}
assert data.day_alias.sum()==2 and data.has_reference.sum()==79
assert data.sigma_fold_h.gt(0).all()
lines=[]
for r in data.itertuples():
    code=src[r.ref_source]
    if r.other_ref_disagrees:
        code+=r'$^{*}$'
    ref='--' if np.isnan(r.ref_h) else f'{r.ref_h:.5f}'
    label={'P':'$P$','2P':'$2P$','X':'DA','?':'--'}[r.relation]
    cells=[r.number,r.name,r.points,r.nights,f'{r.span_d:.1f}',f'{r.P_h:.5f}',
           f'{r.fold_h:.5f}',f'{r.sigma_fold_h:.5f}',f'{r.amplitude_mag:.2f}',
           f'{r.rms_mag:.2f}',f'{r.delta_bic_next:.1f}',f'{r.loo_same}/{r.nights}',ref,code,label]
    lines.append(' & '.join(map(str,cells))+r' \\')
(root/'rows.tex').write_text('\n'.join(lines)+'\n')
