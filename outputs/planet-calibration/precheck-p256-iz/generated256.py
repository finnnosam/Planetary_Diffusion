"""The three observation fields must never affect a physical decision."""
import sys
import numpy as np
from run256 import OUT,save
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim


def equal(a,b):
    assert a.keys()==b.keys()
    for k,v in a.items():
        if isinstance(v,np.ndarray):
            assert np.array_equal(v,b[k],equal_nan=True),k


def run(n,seed,threads,steps):
    params = dict(threads=threads)
    if 1001<=seed<=1006:
        params.update(claim_rule='local',flow_power='physical')
    g = CubeSphere(n)
    a,b = [PlateSim(g,seed=seed,t0=-250.,params=params.copy()) for _ in range(2)]
    seen = 0
    for t in range(steps):
        for s in (a,b):
            s.step()
        equal(a.state(),b.state())
        for x,y in zip(a.plates,b.plates,strict=True):
            assert x.id==y.id
            equal(vars(x),vars(y))
        assert a.erosion_totals==b.erosion_totals and len(a.events)==len(b.events)
        assert getattr(a,'slab_supply',None)==getattr(b,'slab_supply',None)
        if a.mantle.flow is not None:
            np.testing.assert_array_equal(a.mantle.flow.H,b.mantle.flow.H)
            assert a.mantle.flow.record.deposited_kg==b.mantle.flow.record.deposited_kg
        u,v = getattr(a,'_slab_pending',None),getattr(b,'_slab_pending',None)
        assert (u is None)==(v is None)
        if v is not None:
            assert len(u)==len(v)==10
            for x,y in zip(u[:7],v[:7],strict=True):
                np.testing.assert_array_equal(x,y)
            seen += len(v[0])
            b._slab_pending = v[:7]
        if t%10==9:
            print(seed,t+1,seen,flush=True)
    save(OUT/f'identity-{n}-{seed}-{threads}.csv',[dict(n=n,seed=seed,threads=threads,steps=steps,seen=seen)])


if __name__=='__main__':
    run(*map(int,sys.argv[1:]))
