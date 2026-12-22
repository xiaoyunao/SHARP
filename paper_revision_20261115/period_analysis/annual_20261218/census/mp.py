import pandas as pd, requests,bs4,concurrent.futures,re
from urllib.parse import quote
from pathlib import Path
p=Path('/tmp/mp855')
p.mkdir(exist_ok=True)
d=pd.read_csv('periods.csv').merge(pd.read_csv('census/catalogs.csv'))
def one(r):
 u='https://mp3c.oca.eu/bodies/'+quote(r.name,safe='')+'/'
 f=p/str(r.number)
 try:
  if not f.exists():
   res=requests.get(u,timeout=20)
   res.raise_for_status()
   f.write_bytes(res.content)
  s=bs4.BeautifulSoup(f.read_bytes(),'html.parser').get_text(' ',strip=True)
  m=re.search('Rotational Period (.*?)Period quality',s)
  val=m[1].strip() or 'unlisted' if m and re.search(r'\b'+str(r.number)+r'\b',s) else 'unverified'
 except requests.RequestException:val='unverified'
 return dict(number=r.number,mp3c=val,mp3c_url=u)
with concurrent.futures.ThreadPoolExecutor(4) as pool:
 for i,row in enumerate(pool.map(one,d.sort_values(['sbdb_period_h','survey2026','damit_h','lcdb_summary'],na_position='first').itertuples())):
  pd.DataFrame([row]).to_csv('census/mp.csv',mode='a' if i else 'w',index=False,header=i==0)
