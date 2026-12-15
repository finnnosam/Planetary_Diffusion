"""Track the changing outlets and prepare closely spaced, checked departures."""
import argparse
import csv
import numpy as np

from scripts.earth_windows import ROOT,CACHE,OUT,control,forced,Driven
from scripts.earth_window_read import Regions,instrument,bed_fields
from scripts.earth_event_atlas import save
from erosion import measure


def inspect(begin,end,ages,anchor,region,tag):
    rows = []
    sites = []
    with open(OUT/'control/regions.csv') as f:
        for row in csv.DictReader(f):
            if row['region']==anchor and end<=int(row['age'])<=begin:
                sites.append(int(row['gate']))
    sites = np.unique([k for k in sites if k>=0])
    reg = None
    where = []
    def observe(sim,hosts,st):
        nonlocal reg
        g = sim.g
        t = int(-sim.t)
        if reg is None:
            reg = Regions(g)
        p = reg.paths
        node = reg.anchors[anchor]
        sub = reg.masks[region]&(p['key'][begin]>=0)
        values = bed_fields(sim,st)
        if t<begin:
            m = measure(g,p,sub,node,t,'before',values['pre'],sim.diagnostic['presea'])
            rows.append(m)
        rows.append(measure(g,p,sub,node,t,'after',values['z'],sim.sea_level))
        for k in sites:
            where.append(dict(age=t,site=k,plate=sim.owner[k],x=reg.x[k],y=reg.y[k],
                              sea=sim.sea_level,presea=getattr(sim,'diagnostic',{}).get('presea',np.nan),
                              **{a:x[k] for a,x in values.items()}))
        if t in ages and not (CACHE/f'restart-{t:03}.npz').exists():
            sim.__class__ = Driven
            for name in ('moves','diagnostic'):
                vars(sim).pop(name,None)
            forced.save_checkpoint(ROOT,CACHE,sim,hosts)
        instrument(sim)

    control(begin,end,observe)
    print(anchor,reg.anchors[anchor],flush=True)
    save(OUT/f'outlets-{tag}.csv',rows)
    save(OUT/f'limits-{tag}.csv',where)
    for r in rows:
        print(r['age'],r['label'],r['gate'],round(r['sill'],2),round(r['sea'],2),round(r['main'],3),
              round(r['raw'],3),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('begin',type=int)
    p.add_argument('end',type=int)
    p.add_argument('ages',type=int,nargs='*')
    p.add_argument('--anchor',default='Amazon_west')
    p.add_argument('--region',default='Amazon')
    args=p.parse_args()
    inspect(args.begin,args.end,args.ages,args.anchor,args.region,f'{args.anchor}-{args.begin}')
