"""Station-only rendering from measured cutouts. Run in the private working directory."""
import sys,csv,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from render_candidate import draw, np, Time
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def load(num):
    frames=[]
    for j in range(3):
        with np.load(f'{num}_{j}.npz') as a:
            c=a['chip']
            r=json.loads(a['meta'].item())
        assert c.shape==(181,181) and r['case']==num
        sky=float(np.nanmedian(c))
        noise=float(1.4826*np.nanmedian(abs(c-sky)))
        r['display_limits']=[sky-1.65*noise,sky+3.9*noise]
        x,y=r['marker_xy_native_0']
        yy,xx=np.indices(c.shape)
        radius=np.hypot(xx-x,yy-y)
        use=radius<4
        weights=c[use].astype(float)-np.nanmedian(c[(radius>6)&(radius<12)])
        r['centroid_offset_px']=float(np.hypot(np.average(xx[use]-x,weights=weights),
                                                np.average(yy[use]-y,weights=weights)))
        r['peak_over_sky_rms']=float(weights.max()/noise)
        r['extended_columns']=int((np.sum(abs(c-sky)>10*noise,axis=0)>=20).sum())
        frames.append((c,r))
    return frames

def sheet(data,zoom,filename):
    fig=plt.figure(figsize=(10,3.74*len(data)),facecolor='#10151b')
    h=fig.get_figheight()
    for i,(num,frames) in enumerate(data.items()):
        top=h-i*3.74
        r=frames[0][1]
        fig.text(.021,(top-.26)/h,f'Case {num}',size=14,weight='bold',color='white')
        fig.text(.185,(top-.26)/h,r['mid_UTC'][:10],size=12,color='#b9cee2')
        fig.text(.977,(top-.26)/h,'Target-centered   /   49 px' if zoom else
                 'Common field   /   181 px',ha='right',color='#b9cee2',size=11)
        for j,(chip,r) in enumerate(frames):
            ax=fig.add_axes([.02+.322*j,(top-3.57)/h,.316,3.16/h])
            x,y=r['marker_xy_native_0']
            if zoom:
                u,v=int(round(x))-24,int(round(y))-24
                chip=chip[v:v+49,u:u+49]
                assert chip.shape==(49,49)
                x-=u
                y-=v
            lo,hi=r['display_limits']
            ax.imshow(chip,origin='lower',cmap='gray',vmin=lo,vmax=hi,interpolation='nearest')
            for dx,dy in ((0,1),(0,-1),(1,0),(-1,0)):
                a=np.array([5.3,9.] if zoom else [5.3,14.3])
                ax.plot(x+a*dx,y+a*dy,color='#00ff66',lw=1.4,solid_capstyle='butt')
            for height,va,label in [(.97,'top',Time(r['mid_UTC'],precision=0).isot[11:]+' UTC'),
                                    (.033,'bottom',f"W = {r['W']:.2f}")]:
                ax.text(.03,height,label,transform=ax.transAxes,va=va,fontsize=11,
                        color='white',bbox=dict(facecolor='black',alpha=.72,pad=2,edgecolor='none'))
            ax.set_axis_off()
    fig.savefig(filename,dpi=190)
    plt.close(fig)

if __name__=='__main__':
    nums=sorted({int(p.stem.split('_')[0]) for p in Path('.').glob('*_2.npz')})
    data={n:load(n) for n in nums}
    assert nums==[61,69,73,90,91,92,94,96,104,109]
    dest=Path('products')
    dest.mkdir(exist_ok=True)
    fields=['case','night','image','objID','mid_UTC','W','distance_from_first_arcsec',
            'exptime_s','header_minus_table_s','pixel_scale_arcsec','centroid_offset_px',
            'peak_over_sky_rms','extended_columns','sha256_chip']
    with (dest/'frames.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore',lineterminator='\n')
        w.writeheader()
        for n,frames in data.items():
            chips,rows=zip(*frames)
            w.writerows(rows)
            draw(chips,rows,dest/f'case{n}.pdf')
    sheet(data,False,dest/'fields.png')
    sheet(data,True,dest/'centers.png')
