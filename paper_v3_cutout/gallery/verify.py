from pathlib import Path
import csv
import json
from PIL import Image
from pypdf import PdfReader
from collect import here
import sys

records=[row for line in sys.stdin for row in json.loads(line)[1]]
rows=list(csv.DictReader((here/'frames.csv').open()))
assert len(rows)==len(records)==30
for r,exp in zip(rows,records):
    for k,v in exp.items():
        assert r[k]==str(v)
    assert abs(float(r['header_minus_table_s']))<.5
    assert len(r['sha256_chip'])==64
for f in here.glob('case*.pdf'):
    pages=PdfReader(f).pages
    assert len(pages)==1 and [a.image.size for a in pages[0].images]==[(181,181)]*3
assert len(list(here.glob('case*.pdf')))==10
for name in ['centers','fields']:
    img=Image.open(here/(name+'.png'))
    assert img.size==(1900,7106)
    img.verify()
print('Verified ten triplets and both sheets')
