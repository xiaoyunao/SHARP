from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import LogLocator, NullFormatter

BLUE, ORANGE, GREEN = "#24658a", "#bf5b25", "#287460"
INK, GRAY, PALE = "#1f2930", "#78858e", "#edf0f2"
MAG = r"$W$ [mag]"
def style(statistical=False):
    plt.rcParams.update({"font.family": "serif" if statistical else "sans-serif",
        "font.sans-serif": ["DejaVu Sans"],
        "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
        "mathtext.fontset": "stix" if statistical else "dejavusans",
        "font.size": 9, "axes.titlesize": 9.2, "axes.labelsize": 9, "xtick.labelsize": 8.3,
        "ytick.labelsize": 8.3, "legend.fontsize": 8, "axes.linewidth": .65,
        "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out",
        "ytick.direction": "out", "xtick.major.width": .65, "ytick.major.width": .65,
        "xtick.major.size": 3, "ytick.major.size": 3, "text.color": INK, "axes.labelcolor": INK,
        "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": INK,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.facecolor": "white", "figure.facecolor": "white", "legend.frameon": False})


def title(ax, letter, text):
    ax.set_title(f"({letter}) {text}", loc="left", pad=8)


def save(fig, out, stem, svg=False):
    for ext in ["pdf"]:
        fig.savefig(Path(out)/f"{stem}.{ext}", dpi=320)
    plt.close(fig)


def draw_quality(out, summary):
    out=Path(out); data=out/"data"; grids=np.load(data/"density_grids.npz")
    fig=plt.figure(figsize=(6.6,5.85))
    gs=fig.add_gridspec(2,2,left=.105,right=.902,bottom=.09,top=.946,wspace=.34,hspace=.36)
    a=fig.add_subplot(gs[0,0]); b=fig.add_subplot(gs[0,1]); c=fig.add_subplot(gs[1,0])
    dg=gs[1,1].subgridspec(2,1,height_ratios=[3.3,1],hspace=.06)
    d=fig.add_subplot(dg[0]); dn=fig.add_subplot(dg[1],sharex=d)
    stats=summary["fig05"]
    edges=grids["mag_edges"]
    counts=grids["photo_n"].sum(axis=1)
    a.stairs(counts/1000,edges,fill=True,color=BLUE,alpha=.20,lw=0)
    a.stairs(counts/1000,edges,color=BLUE,lw=1.0)
    frames=pd.read_csv(data/'depth_sample.csv').query('channels>=12').sort_values('native')
    def quant(z):
        return z.native.iloc[np.searchsorted(z.weight.cumsum(),np.array([.25,.5,.75])*z.weight.sum())].values
    q1,med,q3=quant(frames)
    assert np.allclose([q1,med,q3],[18.4384,18.9359,19.1801],atol=.0001)
    assert abs(quant(frames[frames.near_new])[1]-19.1278)<.0001
    a.axvspan(q1,q3,facecolor=ORANGE,alpha=.14,lw=0,zorder=0)
    a.axvline(med,color=ORANGE,lw=1.15,zorder=3)
    a.set(xlim=(9.5,22),ylim=(0,float(counts.max()/1000)*1.16),xticks=[10,13,16,19,22],
          xlabel=MAG,ylabel=r"Measurements [$10^3$]")
    a.text(.045,.93,r"Blank apertures"+'\n'+r"$W_{5\sigma}=18.94$",transform=a.transAxes,
           va="top",ha="left",color=ORANGE,fontsize=8.8,linespacing=1.4)
    title(a,"a","Asteroid magnitudes")
    density_cmap=LinearSegmentedColormap.from_list("count_gray",["#f1f2f3","#bac1c6","#6b7882","#26343f"])
    density_cmap.set_bad("white")
    maxcount=max(grids["photo_n"].max(),grids["astro_n"].max())
    norm=LogNorm(1,10**np.ceil(np.log10(maxcount)))
    for ax,counts,ys in [(b,grids["photo_n"],grids["error_edges"]),(c,grids["astro_n"],grids["radial_edges"])]:
        mesh=ax.pcolormesh(grids["mag_edges"],ys,np.ma.masked_equal(counts.T,0),
                          cmap=density_cmap,norm=norm,shading="flat",rasterized=False)
        ax.set_xlim(9.5,22)
        ax.set_xticks([10,13,16,19,22])
        ax.set_xlabel(MAG)
    ph=pd.read_csv(data/"fig05_b_frozen_trends.csv")
    ph=ph.loc[ph.n.ge(30)]
    x=(ph.g_aper_low+ph.g_aper_high)/2
    halo=[pe.Stroke(linewidth=2.6,foreground="white",alpha=.92),pe.Normal()]
    line,=b.plot(x,ph["median"],color=ORANGE,lw=1.35,zorder=4,label="Asteroid errors")
    line.set_path_effects(halo)
    for col in ["p16","p84"]:
        b.plot(x,ph[col],color=ORANGE,lw=.7,ls=(0,(3,2)),alpha=.9,zorder=3)
    star=pd.read_csv(data/"precision.csv").query('cls == "same" and 13 < W < 18.5')
    b.errorbar(star.W,star.single,yerr=[star.single-star.lo,star.hi-star.single],ls='-',lw=.85,
               marker='o',ms=3.8,mec="white",mew=.5,color=BLUE,zorder=7,label="Stellar repeatability",capsize=1.7)
    b.plot(star.W,star.formal,ls="none",marker="s",ms=3.1,mec=BLUE,mew=.75,mfc="white",zorder=6,label="Stellar errors")
    b.set(yscale="log",ylim=(grids["error_edges"][0],grids["error_edges"][-1]),
          ylabel="Photometric scatter [mag]")
    b.set_xlabel(r"$W$ or $W_{\mathrm{ref}}$ [mag]")
    b.yaxis.set_major_locator(LogLocator(base=10,numticks=5)); b.yaxis.set_minor_formatter(NullFormatter())
    b.legend(loc="upper left",fontsize=7.7,handlelength=1.4,borderpad=.1,labelspacing=.35)
    title(b,"b","Aperture photometry")
    ar=pd.read_csv(data/"fig05_c_frozen_trends.csv")
    ar=ar.loc[ar.n.ge(30)]; x=(ar.g_aper_low+ar.g_aper_high)/2
    line,=c.plot(x,ar["median"],color=ORANGE,lw=1.35,zorder=4)
    line.set_path_effects(halo)
    for col in ["p16","p84"]:
        c.plot(x,ar[col],color=ORANGE,lw=.8,ls=(0,(3,2)),zorder=3)
    c.set(ylim=(0,1),yticks=[0,.2,.4,.6,.8,1],ylabel="Radial O−C [arcsec]")
    c.text(.97,.96,"1″ matching radius",transform=c.transAxes,ha="right",va="top",fontsize=8.0)
    c.legend(handles=[Line2D([],[],color=ORANGE,lw=1.35,label="Median"),
                      Line2D([],[],color=ORANGE,lw=.8,ls="--",label="16th–84th percentiles")],
             loc="upper left",bbox_to_anchor=(0,.88),fontsize=8.0,handlelength=1.4,borderpad=.1,labelspacing=.35)
    title(c,"c","Radial astrometric residual")
    nights=pd.read_csv(data/"fig05_d_nightly_offsets_and_counts.csv",dtype={"night":str})
    t=pd.to_datetime(nights.night,format="%Y%m%d")
    d.scatter(t,nights.dra_median,s=9,color=BLUE,linewidths=0,label=r"$\Delta\alpha\cos\delta$",zorder=3)
    d.scatter(t,nights.ddec_median,s=10,color=ORANGE,marker="x",linewidths=.7,label=r"$\Delta\delta$",zorder=3)
    d.axhline(0,color=GRAY,lw=.65,zorder=1)
    d.set(ylim=(-.15,.49),yticks=[-.1,0,.1,.2,.3,.4],ylabel="Median O−C [arcsec]")
    d.legend(loc="upper right",fontsize=8,ncol=1,handlelength=.8,borderpad=.1,labelspacing=.3)
    d.tick_params(axis="x",labelbottom=False)
    dn.bar(t,nights.n/1000,width=1.25,color="#b9c1c6",linewidth=0)
    dn.set(ylim=(0,max(14,float(nights.n.max()/1000)*1.1)),yticks=[0,10],ylabel=r"$N$ [$10^3$]")
    dn.xaxis.set_major_locator(mdates.MonthLocator(bymonth=[12,2,4,6,8,10]))
    dn.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    dn.set_xlabel("Observing night (2025–2026)")
    dn.set_xlim(pd.Timestamp("2025-11-15"),pd.Timestamp("2026-11-15"))
    title(d,"d",f"Nightly offsets: {stats['night_n']} nights")
    cbax=fig.add_axes([.923,.28,.018,.47])
    cb=fig.colorbar(mesh,cax=cbax)
    cb.solids.set_rasterized(False)
    cb.ax.set_title(r"$N$ / cell",fontsize=8.0,pad=8)
    cb.ax.tick_params(labelsize=8,length=2,width=.6)
    cb.outline.set_linewidth(.55)
    for ax in [a,d]:
        ax.grid(axis="y",color="#cdd2d6",alpha=.4,lw=.45,zorder=0)
        ax.set_axisbelow(True)
    save(fig,out.parent/"manuscript/figures/annual","fig05_measurement_quality")
if __name__=="__main__":
    style(True)
    draw_quality(Path(__file__).parent, json.loads((Path(__file__).parent/"summary.json").read_text()))
