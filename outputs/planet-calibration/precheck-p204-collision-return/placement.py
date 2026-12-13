"""Follow collision volume through the ordinary raster return, comparing two frozen allocations."""
from contextlib import ExitStack
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from planet_tectonics import composition
from planet_tectonics.plates import PlateSim

KINDS = ('nearest', 'overlap', 'surviving')
UPDATE = PlateSim._update_rasters


def plans(primary, contributors, weights, gone, volume):
    """Split extensive deposits by origin, with an explicit fallback to the original site."""
    sites, inv = np.unique(np.column_stack([primary, contributors]).ravel(), return_inverse=True)
    inv = inv.reshape((len(primary), -1))
    loc, cells = inv[:, 0], inv[:, 1:]
    live = weights*(~gone[cells])
    total = live.sum(axis=1)
    absent = total == 0.
    nearest = np.bincount(loc, weights=volume, minlength=sites.size)
    values = {'nearest': nearest}
    for kind, f in [('overlap', weights), ('surviving', live/np.where(absent, 1., total)[:, None])]:
        shares = f*volume[:, None]
        keep = np.where(absent, volume, 0.) if kind == 'surviving' else np.zeros_like(volume)
        np.testing.assert_allclose(shares.sum(1)+keep, volume, rtol=1.e-10, atol=0.)
        v = np.bincount(cells.ravel(), weights=shares.ravel(), minlength=sites.size)
        if keep.any():
            v += np.bincount(loc, weights=keep, minlength=sites.size)
        np.testing.assert_allclose(v.sum(), volume.sum(), rtol=1.e-10, atol=0.)
        values[kind] = v
    return values, absent, inv


def trial():
    primary = np.array([0, 0, 2, 3])
    cs = np.array([[0, 1, 1], [0, 0, 1], [2, 2, 2], [3, 3, 3]])
    volume = np.array([30., 60., 9., 4.])
    area = np.array([2., 3., 2., 4.])
    extinct = np.array([True, False, True, False])
    v, absent, _ = plans(primary, cs, np.full(cs.shape, 1./3.), extinct, volume)
    np.testing.assert_array_equal(absent, [False, False, True, False])
    np.testing.assert_allclose(v['nearest']/area, [45., 0., 4.5, 1.])
    np.testing.assert_allclose(v['overlap']/area, [25., 40./3., 4.5, 1.])
    np.testing.assert_allclose(v['surviving']/area, [0., 30., 4.5, 1.])
    print('Grouped arrivals, nonuniform areas, fixed and missing recipient verified')


def consumed(sim, pl, sites):
    """At the end of pass one, the burial clock has already been advanced or reset."""
    assert sim.p['claim_rule'] == 'nearest' and sim.p['isolated_hidden'] == 'keep'
    due = pl.under[sites] > sim.p['hidden_steps']
    lost = due.copy()
    if due.any():
        nbr = sim.g.nbr[sites[due]]
        stays = pl.mask[nbr] & (pl.under[nbr] <= sim.p['hidden_steps'])
        lost[due] &= ~((nbr < 0) | stays).all(1)
    return lost


def record(sim, k, pl, ws, cs, f, volume):
    assert (sim.owner_slot[ws] == k).all() and not sim.new_crust[ws].any()
    assert sim.world['cont'][ws].all() and pl.cont[cs].all()
    j0 = sim._claim_idx[k, ws]
    sites = np.unique(np.concatenate((j0, cs.ravel())))
    assert (pl.mask[sites] & pl.cont[sites]).all()
    gone = consumed(sim, pl, sites)
    v, absent, inv = plans(j0, cs, f, gone, volume)
    np.testing.assert_array_equal(sites[inv[:, 0]], j0)
    np.testing.assert_array_equal(sites[inv[:, 1:]], cs)
    area = sim.g.area[sites]
    xyz = sim.g.xyz[sites]
    angle = np.linalg.norm(xyz[inv[:, 0], None]-xyz[inv[:, 1:]], axis=2)
    distance = 2*np.arcsin(angle/2)*sim.g.radius/1.e3
    live = f*(~gone[inv[:, 1:]])
    live /= np.where(absent, 1., live.sum(1))[:, None]
    costs = dict(nearest=0., overlap=(distance*f*volume[:, None]).sum(),
                 surviving=(distance*live*volume[:, None]).sum())
    report = dict(plate=pl.id, volume=volume.sum(), cells=ws.size, missing=int(absent.sum()),
                  fallback=volume[absent].sum(), sites=sites.size)
    for kind, assigned in v.items():
        h = assigned/area
        peak = h.argmax()
        portion = np.abs(v['nearest']-assigned).sum()/2
        report[kind] = dict(peak=h[peak], node=int(sites[peak]), depth_volume=assigned[h > 10000.].sum(),
                            lost=assigned[gone].sum(), moved=portion, cost=costs[kind],
                            deep=int((h > 10000.).sum()), readers=int((j0 == sites[peak]).sum()))
    return report, sites, gone


def inspect(sim, log, *args, **kwargs):
    """Look before additions, then after storage, and again after removal before hole filling."""
    spread, geometry, holes = sim._spread_collision, sim._tent_return_geometry, composition.plate_holes
    assert sim.p['remap_rule'] == 'overlap' and sim.p['collision_spread'] == 'earth'
    row = dict(age=int(-sim.t), offered=0., gaps=0., converted=0., ocean=0., eligible=0., deposits=[])
    log.append(row)
    pending = {}

    def split(offered):
        out = spread(offered)
        np.testing.assert_allclose(out.sum(), offered.sum(), atol=0., rtol=1.e-10)
        assert np.all(out >= 0.)
        row['offered'] = offered.sum()
        row['gaps'] = out[sim.new_crust].sum()
        for k, pl in enumerate(sim.plates):
            ws, cs, f = sim._tent[k]
            use = out[ws] > 0.
            if not use.any():
                continue
            ws = ws[use]
            cs, f = cs[use], f[use]
            v = out[ws]
            primary = sim._claim_idx[k, ws]
            old = pl.cont[primary]
            current = sim.world['cont'][ws]
            stable = old & current
            row['ocean'] += v[~old & ~current].sum()
            row['converted'] += v[old != current].sum()
            row['eligible'] += v[stable].sum()
            nodes, group = np.unique(primary, return_inverse=True)
            gain = np.bincount(group, weights=v)/sim.g.area[nodes]
            data = SimpleNamespace(nodes=nodes, check=pl.thick[nodes]+gain.astype(np.float32),
                                   plate=pl, seen=False, gone=None)
            pending[id(pl.mask)] = data
            if stable.any():
                stats, data.sites, data.gone = record(sim, k, pl, ws[stable], cs[stable], f[stable], v[stable])
                row['deposits'].append(stats)
        total = sum(row[k] for k in ('gaps', 'converted', 'ocean', 'eligible'))
        np.testing.assert_allclose(total, row['offered'], rtol=1.e-10, atol=0.)
        return out

    def added(k, pl, wn, own):
        if (data := pending.get(id(pl.mask))) is not None:
            assert data.plate is pl and not data.seen
            np.testing.assert_array_equal(pl.thick[data.nodes], data.check)
            data.seen = True
        return geometry(k, pl, wn, own)

    def marked(mask, nbr):
        if (data := pending.pop(id(mask), None)) is not None:
            assert data.seen and mask is data.plate.mask
            if data.gone is not None:
                np.testing.assert_array_equal(~mask[data.sites], data.gone)
        return holes(mask, nbr)

    with ExitStack() as stack:
        for obj, name, fn in [(sim, '_spread_collision', split), (sim, '_tent_return_geometry', added),
                              (composition, 'plate_holes', marked)]:
            stack.enter_context(patch.object(obj, name, fn))
        UPDATE(sim, *args, **kwargs)
    assert not pending


if __name__ == '__main__':
    trial()
