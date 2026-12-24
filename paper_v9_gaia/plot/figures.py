"""Run from this directory. SHARP: measured rates, elongations and five light curves."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as dates
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator

from pathlib import Path
out=Path('../manuscript/figures/annual')
plt.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','Liberation Serif','DejaVu Serif'],'font.size':10,'axes.titlesize':11,'axes.labelsize':10,'axes.linewidth':.8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,'legend.frameon':False})
fig,(a,b)=plt.subplots(1,2,figsize=(8.3,3.25),layout='constrained')
for ax,tab,title in [(a,'measured_rate','(a) Apparent angular speed'),(b,'elongation','(b) Solar elongation')]:
    t=pd.read_csv('figA1_'+tab+'.csv')
    if ax is a:
        t=t.iloc[1:-1]
        ax.set(xlabel='Angular speed [arcsec/h]',ylabel='Pairs of consecutive positions',xscale='log',yscale='log',xlim=(.1,10000))
    else:
        ax.set(xlabel='Topocentric solar elongation [deg]',ylabel='Known-object associations',xlim=(0,180))
        ax.stairs(t['count'],np.r_[t.lower,t.upper.iloc[-1]],color='#36866c',fill=True,alpha=.25)
    ax.stairs(t['count'],np.r_[t.lower,t.upper.iloc[-1]],color='#36866c')
    ax.set_title(title,loc='left',pad=5)
    ax.set_axisbelow(True)
    ax.grid(True,axis='y',alpha=.18,lw=.55)
fig.savefig(out/'fig07_motion_and_solar_elongation.pdf',dpi=300,bbox_inches='tight',pad_inches=.08)
plt.close(fig)
