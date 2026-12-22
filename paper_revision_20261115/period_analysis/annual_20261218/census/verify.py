from pathlib import Path
import re,pypdf
import pandas as pd
p=Path('census')
a=pd.read_csv(p/'all855.csv')
for name,s in [('periods',a[a.stable]),('full',a)]:
 pages=pypdf.PdfReader(p/(name+'.pdf')).pages
 ids=[int(v) for page in pages[2:] for v in re.findall(r'(?m)^\s*(\d+)\s+[ABC]\s+\d+\s+\d+',page.extract_text())]
 print(name,len(pages),len(ids))
 assert ids==s.number.tolist()
assert len(pd.read_csv(p/'repeat65.csv'))==65
assert len(pd.read_csv(p/'followup5.csv'))==5
assert pd.read_csv(p/'timing.csv').drift_cycles.max()<.005
assert a.sbdb_lookup.isin(['listed','unlisted']).all()
assert a.loc[a.stable,'sigma_h'].gt(0).all()
assert a.loc[a.stable,'relation'].equals(a.loc[a.stable,'relation3'])
