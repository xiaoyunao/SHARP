from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from search import solve
import pandas as pd
g=dict(list(pd.read_parquet('points.parquet').groupby('key')))
rows=[]
for r in pd.read_csv('census/stable.csv').itertuples():
 k=str(r.number)
 a=g[k].copy()
 pre=a.night_id.astype(int)<20260105
 a.loc[pre,'emit']+=30.544/86400
 h=solve((k,a))['P_h']
 rows.append(dict(number=r.number,early=pre.sum(),total=len(a),original=r.P_h,trial=h,drift_cycles=abs(24/h-24/r.P_h)*r.span_d))
d=pd.DataFrame(rows)
print(d.query('early>0 and early<total'),d.drift_cycles.max())
d.to_csv('census/timing.csv',index=False)
