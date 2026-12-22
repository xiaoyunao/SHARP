"""Run from annual_20261218 with the GOTTA scripts directory as argument."""
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0,str(Path('review339').resolve()))
from draw import gotta, panel, plt, points

out=Path(__file__).resolve().parent
d=pd.read_csv(out.parent/'stable.csv').sort_values('number')
assert len(d)==d.number.nunique()==86 and d.stable.all()
d['has_reference']=d.relation.isin(['P','2P'])
d['fold_h']=np.where(d.relation=='2P',d.double_h,d.P_h)
d['order']=np.where(d.relation=='2P',4,2)
d['group']=np.where(d.ref_h.isna(),'candidates5','reference81')
d['position']=d.groupby('group').cumcount()+1
d['row']=(d.position-1)//4+1
d['column']=(d.position-1)%4+1.0
d=d.sort_values(['group','position'],ascending=[False,True])
with tempfile.TemporaryDirectory() as work:
    gotta.ROOT=Path(work)
    for group,subset in d.groupby('group'):
        rows=subset.row.max()
        height=1.75*rows
        fig,axes=plt.subplots(rows,4,figsize=(9.65,height))
        fig.subplots_adjust(left=.089,right=.985,bottom=.43/height,top=1-.43/height,
                            wspace=.80,hspace=.92)
        for ax in axes.flat[len(subset):]:
            ax.remove()
        for ax,(i,r) in zip(axes.flat,subset.iterrows()):
            if r.position==len(subset):
                box=ax.get_position()
                ax.set_position([(.089+.985-box.width)/2,box.y0,box.width,box.height])
                d.at[i,'column']=2.5
            sigma=panel(ax,r,gotta.ROOT)
            d.at[i,'sigma_fold_h']=sigma
            assert int(sum(len(c.get_offsets()) for c in ax.collections
                           if type(c).__name__=='PathCollection'))==r.points
            if r.relation!='2P':
                np.testing.assert_allclose(sigma,r.sigma_h,rtol=1e-6)
            if len(str(r.number)+r['name'])>15:
                ax.title.set_fontsize(9.6)
        fig.savefig(out/(group+'.png'),dpi=400,bbox_inches='tight',pad_inches=.08)
        plt.close(fig)
        print(group,len(subset),flush=True)
d.to_csv(out/'stable86.csv',index=False)
