"""Prepare verified prescribed checkpoints and the unmodified contact geometry."""
from pathlib import Path
from unittest.mock import patch
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p241-divergence'))
from trace241 import BASE, OLD, FULL, OUT as PREV, ROOT, win, forced, prior, read, save, OUTPUTS, mf
from flux241 import records

OUT = OUTPUTS/'earth-continuity-242'


def restore(start,folder):
    short = None
    with patch.object(forced,'_restore_driver',prior.initializer):
        if start==250:
            s,hosts,short = win.start(ROOT)
            s.network_rule = forced.DEFAULT_NETWORK_RULE
            forced.configure_motion(s,crossing_rule='incoming')
        else:
            s,hosts = forced.resume(ROOT,start,folder)
    return s,hosts,short


def geometry(s,hosts,t,path):
    ids = {p.id:k for k,p in hosts.items()}
    ids.update(getattr(s,'remnants',{}))
    d = dict(ids=np.array(list(ids.items())),cont=s.world['cont'],age=s.t-s.world['born'],
             pol=np.array([(i,j,k) for (i,j),k in s.polarity.items()]),
             now=np.array([(i,j,k) for (i,j),k in s.polarity_now.items()]),
             material=getattr(s,'material_owner',s.owner))
    for k in ('owner','btype','b_other','b_normal','trench','conv_rate','new_crust'):
        d[k] = getattr(s,k)
    np.savez(path/f'g{t}.npz',**d)


def run(start,legacy=False):
    path = OUT/('old' if legacy else 'control')
    path.mkdir(parents=True,exist_ok=True)
    end,stops = {250:(228,(240,234,232)),100:(60,(70,66,64)),42:(26,(33,30))}[start]
    expected = {r['age']:r for r in read(BASE/'history.jsonl')} if legacy else records(FULL,[250])
    s,hosts,short = restore(start,OLD if legacy else FULL)
    if start!=250:
        assert win.digest(s.state())==expected[start]['digest']
    for t in range(start-1,end-1,-1):
        hosts,_ = win.advance(s,hosts,short,t+1,ROOT)
        assert win.digest(s.state())==expected[t]['digest'],t
        if not legacy:
            assert s.slab_supply==expected[t]['supply']
        if t in stops and not (path/f'restart-{t:03}.npz').exists():
            forced.save_checkpoint(ROOT,path,s,hosts)
        if t<=max(stops):
            geometry(s,hosts,t,path)
        print(start,t,flush=True)


if __name__=='__main__':
    run(int(sys.argv[1]),len(sys.argv)>2)
