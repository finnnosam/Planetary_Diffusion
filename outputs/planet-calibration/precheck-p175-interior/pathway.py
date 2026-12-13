"""Reproduce inherited Earth under the pass 174 solver and retain restart points."""
from pathlib import Path
import sys
import json
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p174-drowning'))
from earth_trace import ROOT, AGES, original_return, drive, prescribe, rotations, monitor, FIELDS, surface
from scripts.earth_replay import restored
from scripts import plate_checkpoint

REF = ROOT.parent/'earth-support-174/inherited'
OUT = Path(__file__).parent
VERSION = 'p175-inherited-v1'


def snapshot(s, hosts, t):
    s.host_keys = {k:p.id for k,p in hosts.items()}
    try:
        plate_checkpoint._write(s, OUT/f'checkpoint{t}.npz', VERSION)
    finally:
        del s.host_keys


def resume(t):
    s,_ = restored(ROOT/'warm',None,True)
    plate_checkpoint._read(OUT/f'checkpoint{t}.npz',s.g.n,s.seed,s.p['threads'],VERSION,s)
    plates = {p.id:p for p in s.plates}
    hosts = {k:plates[i] for k,i in s.host_keys.items() if i in plates}
    del s.host_keys
    assert s.t == -t
    return s,hosts


def verify(s,t,rows):
    state = s.state()
    row = monitor(s,state)
    for k,v in row.items():
        assert v==rows[250-t][k],(t,k,v,rows[250-t][k])
    if t in AGES:
        with np.load(REF/f'{t:03}.npz') as d:
            for key in FIELDS:
                np.testing.assert_array_equal(state[key],d[key])
            np.testing.assert_array_equal(d['dyn'],s.dyn.astype('f'))
            np.testing.assert_array_equal(d['sediment'],state['sediment_m'])
    return state


@original_return()
def run(start):
    rows = [json.loads(line) for line in (REF/'history.jsonl').read_text().splitlines()]
    if start==250:
        s,meta = restored(ROOT/'warm',None,True)
        hosts = dict(zip(meta['initial_ids'],s.plates,strict=True))
        short = rotations(meta['initial_ids'])
    else:
        s,hosts = resume(start)
    b = np.r_[56089,s.g.nbr[56089]]
    with (OUT/f'log{start}.jsonl').open('x') as log:
        for t in range(start,-1,-1):
            if t != start:
                if t>=240:
                    prescribe(s,short[249-t])
                    s.step()
                else:
                    hosts,_ = drive(s,hosts,ROOT/'stages',t+1)
            state = verify(s,t,rows)
            if t!=start or start==250:
                if t in (180,130,100,80,65,55,52,51,50,40):
                    snapshot(s,hosts,t)
                if t%10==0 or t in (52,51,49):
                    surface(s,t,OUT)
            record = {k:state[k][b].tolist() for k in ('plate_id','crust_thickness_m','elevation_m','sediment_m','continental')}
            print(json.dumps(dict(t=t,**record)),file=log,flush=True)
            if t%10==0 or 49<=t<=55:
                print(t,round(max(record['elevation_m'])),round(max(record['sediment_m'])),flush=True)


if __name__=='__main__':
    run(int(sys.argv[1]) if len(sys.argv)>1 else 250)
