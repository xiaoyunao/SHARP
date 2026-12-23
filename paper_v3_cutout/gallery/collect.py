"""Run in the repository root. Only the measured W values and frame keys leave the controlled tables."""
import sys, json, csv, argparse
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from render_candidate import read_table, require, read_chip, Time, SkyCoord, np
here=Path(__file__).resolve().parent
keys=['night','trk_sub','linkage_id']
def key(r):return tuple(r[x] for x in keys)
def prepare():
    f=Path('paper_followup_20261219')
    ids={key(r):int(r['case_id']) for r in read_table(f/'tables/identity_by_track.csv')
         if r['auto_screen']=='pass' and r['paper_use']=='unresolved' and r['human_positive']=='True'
         and int(r['case_id']) not in (93,98,110,114)}
    assert sorted(ids.values())==[61,69,73,90,91,92,94,96,104,109]
    if '--refresh' in sys.argv:
        m={(r['image'],int(r['oid'])):float(r['mag']) for r in read_table(f/'private/morph.csv')}
    else:
        m={(r['image'],int(r['objID'])):float(r['W']) for r in read_table(here/'frames.csv')}
    obs=read_table(Path('paper_revision_20261115/tables/retained_measurements_midpoint.csv.gz'))
    for k,num in ids.items():
        a=sorted([r for r in obs if key(r)==k],key=lambda r:float(r['midpoint_mjd']))
        assert len(a)==3 and all(r['quality']==r['retained_review_decision']=='True' for r in a)
        coords=np.array([np.fromstring(a[0][c],sep=';') for c in ('ras_deg','decs_deg')]).T
        sky=SkyCoord(*coords.T,unit='deg')
        rows=[]
        for j,r in enumerate(a):
            assert r['image_names'].split(';')[j]==r['image'] and r['objids'].split(';')[j]==r['obj']
            t=Time(float(r['midpoint_mjd']),format='mjd',scale='utc',precision=6)
            rows.append(dict(case=num,night=k[0],image=r['image'],objID=int(r['obj']),mid_UTC=t.isot,
                        W=m[r['image'],int(r['obj'])],distance_from_first_arcsec=sky[0].separation(sky[j]).arcsec))
        print(json.dumps([coords.tolist(),rows],allow_nan=False))
def collect():
    for line in sys.stdin:
        coords,rows=json.loads(line)
        for j,r in enumerate(rows):
            dest=Path(f"{r['case']}_{j}.npz")
            if dest.exists():continue
            try:
                chip=read_chip(Path('/processed1')/r['night']/'L1',np.array(coords),j,r)
                np.savez(dest,chip=chip,meta=json.dumps(r))
                print(dest,flush=True)
            except Exception as e: print(dest,'ERROR',e,flush=True)
if __name__=='__main__':
    if '--collect' in sys.argv: collect()
    else: prepare()
