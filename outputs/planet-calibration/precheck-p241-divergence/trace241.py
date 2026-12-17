"""Observe transfers, burial and front choices without changing the two continuations."""
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p240-incoming'))
from run240 import BASE, OLD, ROOT, OUT as LAST, OUTPUTS, forced, win, mf, prior
from compare237 import read, save
from compare235 import regions, CubeSphere
from planet_tectonics import ocean_area

OUT = OUTPUTS/'earth-divergence-241'
FULL = LAST/'incoming-250'
DEPOSIT = mf.SlabRecord.deposit
EXCLUDE = ocean_area.exclude_corotation


class Trace:
    def __init__(self, sim):
        self.s = sim
        self.n = sim.g.size
        self.reset()

    def reset(self):
        self.moves, self.new, self.zero, self.data = [], [], [], {}

    def move(self, src, old, dst, new):
        take = ~src.cont[old]
        self.moves.append(np.column_stack((self.n*src.id+old[take], self.n*dst.id+new[take])))

    def holes(self, mask, nbr):
        v = sys._getframe(1).f_locals
        p = v['pl']
        i = np.flatnonzero(v['new'] & ~p.cont)
        assert self.s.new_crust[v['wn'][i]].all()
        self.new.append(p.id*self.n+i)
        return prior.HOLES(mask, nbr)

    def exclude(self, pl, hidden, slots, omega):
        i = np.flatnonzero(hidden & ~pl.cont & (pl.under == 0))
        same = (omega[slots[i]] == pl.axis*pl.speed).all(1)
        self.zero.append(pl.id*self.n+i[same])
        return EXCLUDE(pl, hidden, slots, omega)

    def loss(self, record, *args):
        v = sys._getframe(2).f_locals
        for k in ('down','site','over','node','born','area','fresh','gone','cell','source','entry','under'):
            self.data[k] = v[k]
        self.data['mass'] = args[2]
        return DEPOSIT(record, *args)

    def frame(self, folder, t, hosts):
        s, d = self.s, self.data
        ids = {p.id:k for k,p in hosts.items()}
        ids.update(getattr(s,'remnants',{}))
        d['ids'] = np.array(list(ids.items()))
        d['moves'] = np.vstack(self.moves+[np.empty((0,2),int)])
        for k, a in [('new',self.new),('zero',self.zero)]:
            d[k] = np.concatenate(a+[np.empty(0,int)])
        live = []
        for p in s.plates:
            i = np.flatnonzero(p.mask & ~p.cont)
            live.append(np.column_stack((self.n*p.id+i, p.born[i], p.under[i], s._forward_nodes(p)[i])))
        d['live'] = np.vstack(live)
        d['polarity'] = np.array([(a,b,v) for (a,b),v in s.polarity.items()],int).reshape(-1,3)
        d['labels'] = s.owner
        d['cont'] = s.world['cont']
        d['born_world'] = s.world['born']
        for k, a in [('visible',s._slab_front),('covered',getattr(s,'_slab_covered',None))]:
            if a is not None:
                d[k] = np.column_stack(a[:3])
        if 'gone' in d:
            j = d['gone']
            np.testing.assert_allclose(d['area'][j].sum(),s.slab_supply['removed_m2'],rtol=1.e-12)
            np.testing.assert_allclose(d['mass'].sum(),s.slab_supply['supplied_kg'],rtol=1.e-12)
        np.savez(folder/f'{t}.npz', **d)


def run(start, arm, end):
    folder = OUT/f'{arm}-{start}'
    folder.mkdir(exist_ok=True,parents=True)
    fresh = arm=='full'
    assert fresh or arm=='restart'
    original = FULL if fresh else BASE if start==42 else OLD
    path = FULL if fresh else LAST/f'incoming-{start}'
    expected = {r['age']:r for r in read(path/f"replay-{250 if fresh else start}.jsonl")}
    with patch.object(forced,'_restore_driver',prior.initializer):
        s,hosts = forced.resume(ROOT,start,original)
    digest = win.digest(s.state())
    assert digest == (expected[start] if fresh else next(
        r for r in read(BASE/'history.jsonl') if r['age']==start))['digest']
    s.crossing_rule = 'incoming'
    obs = Trace(s)
    obs.frame(folder,start,hosts)
    assert not getattr(s,'_on_host_move',None)
    s._on_host_move = obs.move
    with patch.object(prior.composition,'plate_holes',obs.holes), \
         patch.object(ocean_area,'exclude_corotation',obs.exclude), \
         patch.object(mf.SlabRecord,'deposit',lambda obj,*x: obs.loss(obj,*x)):
        for t in range(start-1,end-1,-1):
            obs.reset()
            hosts,_ = win.advance(s,hosts,None,t+1,ROOT)
            assert win.digest(s.state())==expected[t]['digest'], t
            assert s.slab_supply==expected[t]['supply'], t
            obs.frame(folder,t,hosts)
            print(arm,start,t,len(obs.data['new']),s.slab_supply['removed'],flush=True)


if __name__=='__main__':
    run(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]))
