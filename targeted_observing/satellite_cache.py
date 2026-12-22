"""Build an offline JPL Horizons station-327 natural satellite cache."""
from datetime import date, datetime, timedelta
import json
from pathlib import Path
import re
import time
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np

SATELLITES = (301,401,402,*range(501,517),*range(601,619),
              *range(701,716),*range(801,809),*range(901,906))
URL = 'https://ssd.jpl.nasa.gov/api/horizons.api'


def query(target, start, stop):
    params = dict(COMMAND=target, OBJ_DATA='NO', MAKE_EPHEM='YES', EPHEM_TYPE='OBSERVER',
                  CENTER=327, START_TIME=start, STOP_TIME=stop, STEP_SIZE='30m',
                  QUANTITIES='1,3,9', ANG_FORMAT='DEG', EXTRA_PREC='YES', CSV_FORMAT='YES')
    url = URL + '?format=json&' + urlencode({k: f"'{v}'" for k,v in params.items()})
    with urlopen(url, timeout=65) as stream:
        return json.load(stream)


def parse(payload, target, start, stop):
    result = payload['result']
    title = re.search(r'Target body name:\s*(.+?)\s+\((\d+)\)', result)
    if not title or int(title[2]) != target or 'Xinglong' not in result:
        raise ValueError(f'Unexpected target or observatory for {target}')
    lines = result.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
    if len(lines) != (stop-start).days*48+1:
        raise ValueError('Incomplete time range')
    data = []
    for i,line in enumerate(lines):
        row=line.split(',')
        if datetime.strptime(row[0].strip(), '%Y-%b-%d %H:%M') != datetime.combine(start, datetime.min.time()) + timedelta(minutes=i*30):
            raise ValueError('Irregular epochs')
        data.append([float(row[3]),float(row[4]),float(row[7]) if row[7].strip()!='n.a.' else np.nan])
    values = np.asarray(data)
    if not np.isfinite(values[:,:2]).all() or (abs(values[:,1])>90).any():
        raise ValueError('Invalid astrometry')
    return title[1].strip(),values


def build(folder, start, stop):
    folder=Path(folder)
    folder.mkdir(parents=True,exist_ok=True)
    names=[]; series=[]; errors=[]
    for target in SATELLITES:
        path=folder/f'{target}.json'
        try:
            if path.exists():
                payload=json.loads(path.read_text())
            else:
                time.sleep(1)
                payload=query(target,start,stop)
            name,values=parse(payload,target,start,stop)
            if not path.exists():
                path.write_text(json.dumps(payload))
            names.append(name);series.append(values)
            print(target,name,flush=True)
        except Exception as exc:
            print(target,repr(exc),flush=True)
            errors.append(target)
    if errors:
        raise ValueError(f'Missing satellites {errors}')
    np.savez_compressed(folder/'satellites.npz', ids=SATELLITES, names=names,
                        start=start.isoformat(), stop=stop.isoformat(), values=series)


if __name__=='__main__':
    import sys
    build(sys.argv[1],date.fromisoformat(sys.argv[2]),date.fromisoformat(sys.argv[3]))
