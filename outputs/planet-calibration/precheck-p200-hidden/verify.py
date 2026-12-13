"""Nearest and independent storage checks for the two paths into a retirement."""
from types import SimpleNamespace
import numpy as np

from planet_grid.fields import nearest_nodes, rotation
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.events import EventsMixin
from layers import exposed, buried
from examples import setup, line, stack, uniform


def dual():
    g = SimpleNamespace(size=4, area=1.e9*np.array([1., 1., .5, 2.]),
                        nbr=np.array([[1,-1], [0,2], [1,3], [2,-1]]),
                        dist=np.array([[1.,0.], [1.,2.], [2.,1.], [1.,0.]])*40000)
    sim, src, dst = setup(g)
    src.mask[:3] = src.cont[:3] = True
    src.thick[:3] = 40000.
    # The middle donor belongs to the left reader. The receiving raster
    # has two isolated sites while the original three columns touch.
    k, j = np.array([0, 3]), np.array([0, 2])
    for mode in ['original', 'capacity', 'dual', 'both']:
        sh, _ = EventsMixin._merge_shares(sim, src, k, j, ~dst.mask[k], dst)
        d = exposed(sim, src, k, j, dst, sh, mode)
        good = mode in ('dual', 'both')
        np.testing.assert_allclose(sh['thick'][j], [40000., 30000.] if good else [80000., 10000.])
        assert d['beyond_km2'] == (0. if good else 1000.)
        print(mode, 'connected source', d['travel_km'], sh['thick'][j])


def carry(mode):
    g = CubeSphere(16)
    sim, src, dst = setup(g)
    sim.plates = [src, dst]
    sim.owner.fill(dst.id)
    sim._merge_read = np.zeros(g.size, bool)
    sim.p['continental_sediment'] = True
    sim.t = -100
    sim._merge_conservative = lambda: True
    src.Q = rotation([1, -2, 3], .63)
    pos = nearest_nodes(g, g.xyz@src.Q.T)
    k = np.bincount(pos).argmax()
    ids = np.flatnonzero(pos == k)
    assert len(ids) > 1
    src.mask[ids] = src.cont[ids] = True
    dst.mask[:] = dst.cont[:] = True
    dst.thick[:] = 38000.
    for field, amount in zip(('thick','sed','rock','cold'), (41000., 2000., 400., 29000.)):
        getattr(src, field)[ids] = amount
    a = g.area
    log = []
    buried(sim, src, EventsMixin._carry_hidden, log, mode)
    assert log[0]['error'] < 1.e-6
    np.testing.assert_allclose(a@(dst.thick-38000.), a[ids].sum()*41000., rtol=1.e-6)
    if mode in ('hidden', 'both'):
        assert dst.thick.max() <= 79000. and np.all(dst.thick >= 38000.)
    else:
        assert dst.thick.max() > 79000.
    print(mode, 'buried', len(ids), dst.thick.max(), log[0]['error'])


if __name__ == '__main__':
    line([1., .5, .1], [1., .5, 2.], [1., .5, .1])
    stack()
    uniform(16)
    dual()
    for mode in ['original', 'dual', 'hidden', 'both']:
        carry(mode)
