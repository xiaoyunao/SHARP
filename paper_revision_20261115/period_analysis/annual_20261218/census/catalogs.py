"""Crossmatch by permanent number. Usage: python census/catalogs.py CACHE_PREFIX LCDB_ZIP"""
from pathlib import Path
import pandas as pd
import sys,zipfile,re,hashlib
from bs4 import BeautifulSoup
prefix=sys.argv[1]
def file(k):return Path(prefix+k)
d=pd.read_csv('periods.csv')[['number']].set_index('number')
z=zipfile.ZipFile(sys.argv[2])
def join(values):
    return '|'.join(dict.fromkeys(str(v) for v in values if pd.notna(v)))
for tag in ['summary','details','ambiguous','spinaxis']:
    current=None
    hits={}
    for raw in z.open('lc_'+tag+'_pub.txt'):
        line=raw.decode('latin1').rstrip()
        if line[:7].strip().isdigit():current=int(line[:7])
        elif line[:7].strip() or not line:current=None
        if current not in d.index:continue
        values=hits.setdefault(current,[])
        field={'summary':line[144:158],'details':line[144:158],'ambiguous':line[46:60],'spinaxis':line[113:125]}[tag]
        m=re.search(r'\d+(?:\.\d+)?',field)
        if m:values.append(float(m[0]))
    d['lcdb_'+tag]=[join(hits[n]) or 'entry' if n in hits else '' for n in d.index]
for file_id,col,field in [('0','tess2025','Per'),('ztf','ztf_tess2024','Prot'),('spin_results','survey2026','P'),('spin_results_partial','partial2026','P')]:
    a=pd.read_csv(file(file_id),sep='\t' if field!='P' else r'\s+',comment='#',low_memory=False)
    a['num']=pd.to_numeric(a['ast' if field=='P' else 'MPC'],errors='coerce')
    d[col]=a.groupby('num')[field].agg(join)
a=pd.read_csv(file('asteroids')).set_index('number')
for n in d.index.intersection(a.index).astype(int):
    assert file('m'+str(n)).exists()
    soup=BeautifulSoup(file('m'+str(n)).read_bytes(),'html.parser')
    vals=[v.text for v in soup.select('[title="Period"]')]
    d.loc[n,'damit_h']=join(vals)
    d.loc[n,'damit_url']='https://damit.cuni.cz/projects/damit/asteroids/view/'+str(int(a.at[n,'id']))
    d.loc[n,'damit_refs']=join([v.get_text(strip=True) for x in soup.select('[data-content]') if 'references/view' in x['data-content'] for v in BeautifulSoup(x['data-content'],'html.parser').select('a[href*="references/view"]')])
d.to_csv('census/catalogs.csv')
for p in [file(k) for k in ['0','ztf','spin_results','spin_results_partial','asteroids']]+[Path(sys.argv[2])]:
    print(p.name,hashlib.sha256(p.read_bytes()).hexdigest())
