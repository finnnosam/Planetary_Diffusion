"""Capture actual pass 215 retirement operations. No solver or checkpoint changes."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p216-tracks'))
from collect import CACHE, ROOT, RUN, Trace, forced, win
from planet_grid.paths import OUTPUTS
from planet_grid.fields import nearest_nodes
from planet_tectonics import events, slab_supply

OUT = OUTPUTS/'earth-tracks-217'
LEDGER = OUT/'ledger'


def snapshot(p, i):
    return {name:getattr(p,name)[i].copy() for name in ('mask','cont','born','orog','thick')}


class Record(Trace):
    def merge(self, big, small):
        # All indexed writes are local to this call. Record the states on either
        # side of the main weld separately from any subsequent hidden carries.
        assert self._merge_conservative()
        self.pending = big, small, snapshot(big,slice(None)), {}
        original = events.spread_columns

        def spread(pl, dst, src, area):
            assert pl is big
            self.pending[3].update(seam=dst.copy(), source=src.copy())
            return original(pl,dst,src,area)

        with patch.object(events, 'spread_columns', spread):
            super().merge(big,small)
        self.finish()

    def _merge_shares(self, small, k, j, free, big):
        sh, take = super()._merge_shares(small,k,j,free,big)
        d = self.pending[3]
        own = self.owner[self._forward_nodes(small)] == small.id
        orphan = np.flatnonzero(own & small.mask & small.cont & ~self._merge_read)
        d.update(k=k, j=j, take=take, share=sh['thick'][j], orphan=orphan,
                 missing=small.thick[orphan], seam=np.empty(0,'i4'), source=np.empty(0,'i4'))
        return sh,take

    def finish(self):
        if self.pending is None:
            return
        big,small,pre,d = self.pending
        self.pending = None
        nodes = np.unique(np.concatenate([d['k'],d['seam'],d['source']]))
        self.write(small,big,nodes,{name:a[nodes] for name,a in pre.items()},d)

    def _carry_columns(self, small, P, js):
        self.finish()
        k = nearest_nodes(self.g,(self.g.xyz[js]@small.Q.T)@P.Q)
        nodes = np.unique(k)
        pre = snapshot(P,nodes)
        taken = super()._carry_columns(small,P,js)
        self.write(small,P,nodes,pre,dict(k=k,j=js,filled=taken))
        return taken

    def write(self, small, big, nodes, pre, d):
        fields = dict(src=small.id,dst=big.id,nodes=nodes,from_Q=small.Q,to_Q=big.Q,**d)
        for label,items in [('pre',pre),('post',snapshot(big,nodes)),('donor',snapshot(small,d['j']))]:
            fields.update({label+'_'+name:a for name,a in items.items()})
        self.blocks.append(fields)


def record(start,end):
    LEDGER.mkdir(parents=True,exist_ok=True)
    expected = {r['age']:r['hash'] for r in json.loads((ROOT/RUN/'response.json').read_text())}
    if start==250:
        sim,hosts,short = win.start(ROOT)
        sim.advect_domains = True
        sim.parent_frame = 'retain'
        sim.crossing_rule = 'material'
    else:
        sim,hosts = forced.resume(ROOT,start,RUN)
        short = None
    sim.__class__ = Record
    original = slab_supply.collect

    def removal(s,pl,wn,hidden,gone):
        removed.append(np.flatnonzero(gone)+pl.id*s.g.size)
        return original(s,pl,wn,hidden,gone)

    assert win.digest(sim.state()) == expected[start]
    for age in range(start-1,end-1,-1):
        sim.blocks,sim.weld,sim.moves,removed = [],[],[],[]
        with patch.object(slab_supply,'collect',removal):
            hosts,_ = win.advance(sim,hosts,short,age+1,ROOT)
        if win.digest(sim.state())!=expected[age]:
            raise ValueError(f'Changed state at {age} Ma')
        win.water(sim)
        with np.load(CACHE/f'{age:03}.npz') as d:
            assert str(d['digest'])==expected[age]
            np.testing.assert_array_equal(win.keys(sim),d['live'].cumsum())
            np.testing.assert_array_equal(sim.entered,d['entered'].cumsum())
            np.testing.assert_array_equal(sim.reader,d['reader'].cumsum())
            np.testing.assert_array_equal(np.concatenate(sim.weld+[np.empty(0)]),d['weld'])
            np.testing.assert_array_equal(np.concatenate(sim.moves+[np.empty((2,0))],axis=1),d['moves'])
        assert removed
        extra = {f'{i}_{k}':v for i,b in enumerate(sim.blocks) for k,v in b.items()}
        np.savez_compressed(LEDGER/f'{age:03}.npz',digest=expected[age],count=len(sim.blocks),
                            removed=np.concatenate(removed).astype('i4'),**extra)
        if age%5==0:
            print(age,'verified',len(sim.blocks),'blocks',flush=True)


if __name__=='__main__':
    for a,b in zip(sys.argv[1::2],sys.argv[2::2],strict=True):
        record(int(a),int(b))
