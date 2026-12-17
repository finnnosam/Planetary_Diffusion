"""Passively record the simulator's oceanic activation edges and dates."""
import json
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p235-contact'))
from contact235 import OLD, OUT as SOURCE, BASE, ROOT, win, forced, initializer, diagnostics, OUTPUTS, mf
from planet_tectonics import composition

OUT = OUTPUTS/'earth-inventory-236'
CELL = 95275
holes = composition.plate_holes


class Observe:
    def __init__(self):
        self.rows = []

    def watch(self,mask,nbr):
        hole,src = holes(mask,nbr)
        v = sys._getframe(1).f_locals
        s,p,k,w = (v[j] for j in ('self','pl','k','wn'))
        n = s.g.size
        base = p.id*n
        a = np.flatnonzero(v['new'] & ~p.cont)
        b = np.flatnonzero(hole & ~p.cont[src])
        gap = s.new_crust[w[a]]
        ws,cs,wt = s._tent[k]
        i = np.searchsorted(ws,w[a[~gap]])
        np.testing.assert_array_equal(ws[i],w[a[~gap]])
        assert np.allclose(wt[i],1/9)
        edge = np.full((len(a)+len(b),9),-1,dtype=int)
        edge[np.flatnonzero(~gap)] = base+cs[i]
        edge[len(a):] = base+src[b,None]
        self.rows.append(dict(dst=base+np.r_[a,b],kind=np.r_[gap.astype(int),np.full(len(b),2,int)],
                              edge=edge,birth=-p.born[np.r_[a,src[b]]],again=v['gone'][np.r_[a,b]]))
        return hole,src

    def write(self,s,folder,t):
        z = {k:np.concatenate([r[k] for r in self.rows]) for k in self.rows[0]}
        self.rows.clear()
        ocean = np.concatenate([p.id*s.g.size+np.flatnonzero(p.mask & ~p.cont)
                                for p in sorted(s.plates,key=lambda p:p.id)])
        z['ocean'] = np.diff(ocean,prepend=0).astype('i4')
        np.savez_compressed(folder/f'edge-{t:03}.npz',**z)
        area = s.g.area[z['dst']%s.g.size]/1e6
        return dict(copy=area[z['kind']==0].sum(),ridge=area[z['kind']==1].sum(),
                    hole=area[z['kind']==2].sum(),again=area[z['again']].sum())


def prescribed(start,end):
    OUT.mkdir(exist_ok=True)
    expected = {r['age']:r for r in map(json.loads,(BASE/'history.jsonl').read_text().splitlines())}
    with patch.object(forced,'_restore_driver',initializer):
        if start==250:
            sim,hosts,short = win.start(ROOT)
            sim.network_rule = forced.DEFAULT_NETWORK_RULE
            forced.configure_motion(sim)
        else:
            sim,hosts = forced.resume(ROOT,start,BASE if start in (85,42) else OLD)
            short = None
    obs = Observe()
    with patch.object(composition,'plate_holes',obs.watch), (OUT/f'control-{start}.jsonl').open('w') as log:
        for age in range(start,end-1,-1):
            if age<start:
                hosts,_ = win.advance(sim,hosts,short,age+1,ROOT)
            assert win.digest(sim.state())==expected[age]['digest'],age
            m = diagnostics(sim)['supplied']
            np.testing.assert_allclose(m,expected[age]['supplied'],rtol=1e-12)
            if age<start:
                row = obs.write(sim,OUT,age)
                print(json.dumps(dict(age=age,water=win.water(sim),supplied=m,**row)),file=log,flush=True)
                print(age,row,flush=True)


if __name__=='__main__':
    prescribed(*map(int,sys.argv[1:]))
