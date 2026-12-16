"""One event viewer for the original outliers, new regressions and newly seen errors."""
import json
from pathlib import Path

import numpy as np
from audit222 import OUT, OLD, load, sample, distance, save
from paths222 import cohorts, paths


def build():
    cells,xyz,tr,topo,use = sample()
    runs = paths()
    events = {k:load(k+'-events',OUT) for k in runs}
    gaps = {k:distance(r['pos'],topo['xyz'][:151]) for k,r in runs.items()}
    group = {k:cohorts(gaps['control'][-1],v[-1]) for k,v in gaps.items()}
    ids = np.flatnonzero(np.logical_or.reduce([g[-1]>250 for g in gaps.values()]))
    issues,sites = [],[]
    for j in ids:
        site = dict(id=int(j+1),lon=float(cells[j]%360-179.5),lat=float(89.5-cells[j]//360))
        for name in runs:
            e = events[name]
            k = j
            assert e['site'][k]==j+1
            status = next((s for s,m in group[name].items() if m[j]),'absent')
            z = gaps[name][:,j]
            record = dict(err=[round(float(x),1) if np.isfinite(x) else None for x in z],group=status)
            record.update(stop=int(e['stop'][k]),reason=str(e['cause'][k]))
            for f in ['attempt','owner','buried','host','target','cont']:
                record[f] = e[f][:,k].tolist()
            site[name] = record
            if name=='control' or status!='new_far':
                continue
            b = events['control']
            changed = np.flatnonzero(e['host'][:,k]!=b['host'][:,j])
            crossed = np.flatnonzero(z>250)[0]
            t = int(changed[0]) if len(changed) else -1
            issues.append(dict(arm=name,site=j+1,lon=site['lon'],lat=site['lat'],
                               first_carrier_change=t,original_host=b['host'][t,j] if t>=0 else None,
                               trial_host=e['host'][t,k] if t>=0 else None,
                               cross250=crossed,cross_host=e['host'][crossed-1,k],
                               cross_target=e['target'][crossed-1,k],cross_attempt=e['attempt'][crossed-1,k],
                               gap40=z[40],gap85=z[85],gap150=z[150],control150=gaps['control'][150,j],
                               worst_growth_step=np.diff(z).argmax(),worst_growth=np.diff(z).max()))
        sites.append(site)
    save(OUT/'regressions.csv',issues)
    page = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    (OUT/'index.html').write_text(page.replace('/*DATA*/',json.dumps(sites,separators=(',',':'))),encoding='utf8')


if __name__=='__main__':
    build()
