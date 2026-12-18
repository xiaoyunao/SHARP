import pandas as pd
import requests,bs4,concurrent.futures,re
from urllib.parse import quote
a=pd.read_csv('periods.csv').query('priority').merge(pd.read_csv('review339/catalogs.csv'))
q=a[a[['sbdb_period_h','lcdb_summary','lcdb_details','lcdb_ambiguous','lcdb_spinaxis','tess2025','ztf_tess2024','survey2026','partial2026','damit_h']].isna().all(axis=1)]
def fetch(r):
    url='https://mp3c.oca.eu/bodies/'+quote(r.name,safe='')+'/'
    try:
        res=requests.get(url,timeout=18)
        s=bs4.BeautifulSoup(res.content,'html.parser').get_text(' ',strip=True)
        m=re.search('Rotational Period (.*?)Period quality',s)
        value=m[1].strip() or 'unlisted' if m and str(r.number) in s else 'unverified'
    except requests.RequestException:
        value='unverified'
    return dict(number=r.number,mp3c=value,mp3c_url=url)
with concurrent.futures.ThreadPoolExecutor(3) as pool:
    rows=list(pool.map(fetch,q.itertuples()))
pd.DataFrame(rows).to_csv('review339/mp3c.csv',index=False)
