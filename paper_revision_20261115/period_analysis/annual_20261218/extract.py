from pathlib import Path
from astropy.io import fits
import pandas as pd
import sys
out=Path(sys.argv[1])
frames=[]
for n in (out/'nights').read_text().split():
    p=Path('/processed1/2025' if n.startswith('2025') else '/processed1')/n/'L4'/f'{n}_matched_asteroids.fits'
    if not p.exists():
        print('missing',n,flush=True)
        continue
    with fits.open(p) as h:
        a=h[1].data
        df=pd.DataFrame({k:a[k].astype(str if k in ['source_file','name'] else float) for k in ['source_file','name','objID','Flag','Flag_ISO','Flag_ISO_Num','Mag_Aper4','Mag_Aper3','Mag_Aper5']})
        df['night']=n
        frames.append(df)
d=pd.concat(frames,ignore_index=True)
print(len(d),d[['Flag_ISO','Flag_ISO_Num']].value_counts().head())
d.to_parquet(out/'flags.parquet',index=False)
