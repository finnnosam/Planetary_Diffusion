"""Coupled branches, same observer and ledgers as pass 240."""
import json
from unittest.mock import patch
import sys
import numpy as np
from control242 import OUT, FULL, BASE, ROOT, win, forced, prior, mf, records, restore, geometry
from run240 import Watch
from compare234 import coords
from age235 import sample
from compare237 import save


def run(start,end,rule,name,origin='full'):
    path = OUT/name
    path.mkdir(parents=True,exist_ok=True)
    if origin=='cohort':
        assert start==42
        s,hosts,short = restore(start,BASE)
        s.crossing_rule = 'incoming'
    elif origin in ('history','continuous'):
        s,hosts,short = restore(start,OUT/origin)
        assert win.digest(s.state())==records(OUT/origin,[250])[start]['digest']
    else:
        s,hosts,short = restore(start,FULL if start in (250,100,42) else OUT/'control')
        if start!=250:
            assert win.digest(s.state())==records(FULL,[250])[start]['digest']
    s.contact_rule = rule
    monitor = Watch(s)
    g = s.g
    lon,lat = coords(g.xyz)
    ages = []
    with (path/f'replay-{start}.jsonl').open('w') as log, patch.object(prior.replay,'OUT',path), \
         patch.object(mf.SlabRecord,'deposit',prior.replay.watch), patch.object(forced,'change_host',monitor.change), \
         patch.object(prior.composition,'plate_holes',monitor.holes):
        for t in range(start-1,end-1,-1):
            monitor.reset()
            hosts,stats = win.advance(s,hosts,short,t+1,ROOT)
            digest = win.digest(s.state())
            ids = {p.id:k for k,p in hosts.items()}
            ids.update(getattr(s,'remnants',{}))
            info = dict(age=t,ids=ids,supply=s.slab_supply,**monitor.stats(),**prior.diagnostics(s),
                        volume=s.continental_volume()/1e9,continent=g.area[s.world['cont']].sum()/1e12,
                        digest=digest,**stats)
            print(json.dumps(info,default=lambda a:a.item()),file=log,flush=True)
            print(name,t,*[stats.get(k,0) for k in ('transform_reads','attached_overlaps','attached_edges')],
                  round(info['peak']),round(info['missing_m2']/1e6),flush=True)
            if 228<=t<=235 or 60<=t<=67 or 26<=t<=31:
                geometry(s,hosts,t,path)
            if 228<=t<=232:
                w = s._forward_nodes(next(p for p in s.plates if p.id==0))[95492]
                ref = sample(np.full(g.size,t),lon,lat)
                valid = np.isfinite(ref)&~s.world['cont']
                local = valid&((g.xyz@g.xyz[w])>np.cos(500e3/g.radius))
                model = s.t-s.world['born']
                def mae(m):
                    return np.average(abs(model[m]-ref[m]),weights=g.area[m])
                ages.append(dict(t=t,w=w,age=model[w],mapped=ref[w],gap=s.new_crust[w],
                                 near=mae(local),world=mae(valid),local_area=g.area[local].sum()/1e6))
                save(path/'ages.csv',ages)
            if t%5==0 or t==start-1:
                np.savez_compressed(path/f'surface-{t}.npz',raw=s._surface[1],H=s.mantle.flow.H)
            if t in (100,42,64,30,232) and not (path/f'restart-{t:03}.npz').exists():
                forced.save_checkpoint(ROOT,path,s,hosts)
            if t==0:
                f = s.mantle.flow
                loads = f.record.layer_loads(f.z_cut,len(f.radii),s.g.radius,f.lmax,factor=f.factor)
                np.savez(path/'loads.npz',radii=f.radii,loads=loads)


if __name__=='__main__':
    run(*map(int,sys.argv[1:3]),*sys.argv[3:])
