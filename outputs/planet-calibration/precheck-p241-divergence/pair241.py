"""Observe the first age comparison, or substitute one or both prior winners."""
import json
from unittest.mock import patch
import sys
import numpy as np
from trace241 import OUT, BASE, OLD, FULL, ROOT, LAST, win, forced, prior, read, mf, save
from flux241 import records

A, B = (13,21), (21,123)


def run(arm):
    observer = arm in ('old','full','restart')
    assert observer or arm in ('A','B','AB')
    folder = OUT/arm
    folder.mkdir(exist_ok=True,parents=True)
    expected = records(FULL,[250])
    if arm=='old':
        expected = {r['age']:r for r in read(BASE/'history.jsonl')}
    start = 100 if arm in ('old','full') else 42
    with patch.object(forced,'_restore_driver',prior.initializer):
        s, hosts = forced.resume(ROOT,start,{'old':OLD,'restart':BASE}.get(arm,FULL))
    if arm=='restart':
        s.crossing_rule = 'incoming'
        expected = records(LAST/'incoming-42',[42])
        expected[42] = next(r for r in read(BASE/'history.jsonl') if r['age']==42)
    assert win.digest(s.state())==expected[start]['digest']
    assert s.crossing_rule==('material' if arm=='old' else 'incoming')
    original = s._ocean_polarity
    if arm=='restart':
        assert s.polarity[A]==13 and B not in s.polarity
    elif observer:
        assert A not in s.polarity
    else:
        assert s.polarity[A]==21 and B not in s.polarity
        if 'A' in arm:
            s.polarity[A] = 13
    events = []
    def observe(claimed,cont_k,age_k,nclaim,top):
        ids = [pl.id for pl in s.plates]
        for pair in (A,B):
            if pair in s.polarity or not set(pair)<=set(ids):
                continue
            i,j = [ids.index(k) for k in pair]
            assert i<j
            both = claimed[i]&claimed[j]&~(claimed&cont_k).any(0)
            if not both.any():
                continue
            ages = [float(age_k[k,both].mean()) for k in (i,j)]
            w = pair[int(ages[1]<ages[0])]
            if pair==B and 'B' in arm:
                s.polarity[B] = 123
            event = dict(age=t,pair=str(pair),cells=int(both.sum()),left=ages[0],right=ages[1],
                         winner=w,used=s.polarity.get(pair,w))
            print(arm,event,flush=True)
            events.append(event)
            save(folder/'choices.csv',events)
            np.savez(folder/f'contact-{pair[0]}.npz',nodes=np.flatnonzero(both),left=age_k[i,both],
                     right=age_k[j,both],claims=nclaim[both])
        return original(claimed,cont_k,age_k,nclaim,top)

    with patch.object(s,'_ocean_polarity',observe), patch.object(prior.replay,'OUT',folder), \
         patch.object(mf.SlabRecord,'deposit',prior.replay.watch), (folder/f'replay-{start}.jsonl').open('w') as log:
        for t in range(start-1,-1,-1):
            hosts,_ = win.advance(s,hosts,None,t+1,ROOT)
            digest = win.digest(s.state())
            if observer or (arm=='B' and t>=30):
                assert digest==expected[t]['digest'],t
            ids = {p.id:k for k,p in hosts.items()}
            ids.update(getattr(s,'remnants',{}))
            info = dict(age=t,ids=ids,supply=s.slab_supply,digest=digest,water=win.water(s),
                        peak=s._surface[1].max(),sea=s.sea_level,**prior.diagnostics(s))
            print(json.dumps(info,default=lambda a:a.item()),file=log,flush=True)
            if t%5==0:
                print(arm,t,flush=True)
            if observer and B in s.polarity:
                assert A in s.polarity
                return
            if t==0:
                assert B in s.polarity
                np.savez(folder/'surface-0.npz',raw=s._surface[1],H=s.mantle.flow.H)
                flow = s.mantle.flow
                loads = flow.record.layer_loads(flow.z_cut,len(flow.radii),s.g.radius,flow.lmax,factor=flow.factor)
                np.savez(folder/'loads.npz',radii=flow.radii,loads=loads)


if __name__=='__main__':
    run(sys.argv[1])
