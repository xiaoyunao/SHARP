"""Download public comparison tables into a scratch directory before catalogs.py."""
import sys
from pathlib import Path
import pandas as pd
import requests
from urllib.parse import quote
prefix=sys.argv[1]
def save(key,url):
    target=Path(prefix+key)
    if target.exists():return
    r=requests.get(url,timeout=120)
    r.raise_for_status()
    target.write_bytes(r.content)

for key,name in [('0','J/A+A/693/A66'),('ztf','J/AJ/168/181')]:
    save(key,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source='+quote(name)+'&-out.max=unlimited')
for key in ['spin_results','spin_results_partial']:
    save(key,'https://zenodo.org/records/22812438/files/'+key+'?download=1')
save('asteroids','https://damit.cuni.cz/projects/damit/exports/table/asteroids')
def one(r):
    try:
        save('m'+str(r.number),'https://damit.cuni.cz/projects/damit/asteroid_models/related?showAsteroidColumn=0&showStoredFileColumn=1&asteroidId='+str(r.id))
    except requests.RequestException:print(r.number,flush=True)
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(3) as pool:
    list(pool.map(one,pd.read_csv('periods.csv')[['number']].merge(pd.read_csv(prefix+'asteroids')).itertuples()))
