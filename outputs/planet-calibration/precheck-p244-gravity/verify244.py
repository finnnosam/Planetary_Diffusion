"""Check restarts and follow Pacific material across contact, transfer and removal."""
from contextlib import nullcontext
from unittest.mock import patch
import sys
import numpy as np
from earth244 import OUT, ROOT, PATHS, win, mf, prior, forced, records, profile_step, save
import follow242
from audit240 import table, positive, removed


def restart(name,age,path):
    def init(root):
        s,meta = prior.initializer(root)
        if name=='local':
            s.p['claim_rule'] = 'local'
            for k in ('changes','params_effective'):
                meta[k]['claim_rule'] = 'local'
        return s,meta
    with patch.object(forced,'_restore_driver',init):
        s,hosts = forced.resume(ROOT,age,path)
    assert win.digest(s.state())==records(path,[250])[age]['digest']
    if name=='local':
        assert s.p['claim_rule']=='local'
    else:
        assert s.contact_rule==('continuity' if name=='profile' else name)
    return s,hosts,None


def verify(name,start):
    path = PATHS[name]
    log = records(path,[250])
    assert start-8 in log, 'wait for the full comparison window'
    with patch.object(mf.SlabRecord,'advance',profile_step()) if name=='profile' else nullcontext():
        if start in (64,30) and name!='profile':
            with patch.multiple(follow242,OUT=OUT,restore=lambda age,p:restart(name,age,p)):
                follow242.follow(start,start-8,name)
        else:
            s,hosts,_ = restart(name,start,path)
            for t in range(start-1,start-4,-1):
                hosts,_ = win.advance(s,hosts,None,t+1,ROOT)
                assert win.digest(s.state())==log[t]['digest'] and s.slab_supply==log[t]['supply']
                print(name,t,'verified',flush=True)


def check(name):
    path = PATHS[name]
    log = records(path,[250])
    assert len(log)==250
    paid = 0
    for t in range(249,-1,-1):
        if not log[t]['supply']['supplied_kg']:
            continue
        with np.load(path/f'loss-{t:03}.npz') as f:
            new,y = removed(f),positive(f)
            assert all(f['removed_match'][new[a]] for a in y)
            paid += len(y)
    print(name,paid,'positive removals')
    if name=='profile':
        return
    rows = []
    for start in (64,30):
        for r in table(path,f'follow-{start}'):
            if int(r['alive']):
                continue
            t = int(r['t'])
            with np.load(path/f'loss-{t:03}.npz') as f:
                j = (f['down']==int(r['grid']))&(f['site']==int(r['site']))
                assert j.sum()<=1
                rows.append(dict(**r,start=start,area=f['area'][j].sum()/1e6,
                                 host=log[t]['ids'].get(str(f['over'][j][0]),-1) if j.any() else None))
    if rows:
        save(path/'supply-sites.csv',rows)


if __name__=='__main__':
    for arg in sys.argv[2:]:
        if arg=='check':
            check(sys.argv[1])
        else:
            verify(sys.argv[1],int(arg))
