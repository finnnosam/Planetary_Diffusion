"""Recompute the static modern inversion after changing only the reset history."""
import argparse

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.lithosphere import thickness_km
from scripts.earth_relief import infer_aligned
from belts import OUT, ROOT
from forward import advance, setup, settled, rms


def relocate(g, c, z, eligible):
    perm = np.arange(c.sum())
    lon = np.arctan2(g.xyz[c, 1], g.xyz[c, 0])
    band = np.ceil(z[c]/250.)
    for k in np.unique(band[eligible]):
        ix = np.flatnonzero(eligible & (band == k))
        ix = ix[np.argsort(lon[ix], kind='stable')]
        perm[ix] = np.roll(ix, len(ix)//2)
    np.testing.assert_array_equal(np.sort(perm), np.arange(c.sum()))
    np.testing.assert_array_equal(band[perm], band)
    return perm


def run(dated=False, strict=False, slab=False):
    g = CubeSphere(217)
    sim, z, _ = setup(g)
    sim.dyn = np.zeros_like(z)
    c = sim.world['cont']
    with np.load(ROOT/'thermal.npz') as old:
        np.testing.assert_array_equal(old['cont'], c)
        original = old['placed']
        land = old['land']
    tag = 'slab' if slab else 'dated' if dated else 'arc'
    filename = 'slab-events.npz' if slab else 'dated-events.npz' if dated or strict else 'events.npz'
    with np.load(OUT/filename) as f:
        np.testing.assert_array_equal(c, f['c'])
        identity = np.arange(c.sum())
        if strict:
            reset = f['isotope']
            eligible = (land & f['region'])[c]
            occupied = eligible & reset.any(0)
            cases = dict(isotope=identity, elevation=relocate(g, c, z, eligible),
                         footprint=relocate(g, c, z, occupied))
            np.testing.assert_array_equal(reset.any(0), reset.any(0)[cases['footprint']])
        else:
            reset = f['reset']
            cases = {tag: identity, tag+'-shift': f['perm']}
    for perm in cases.values():
        np.testing.assert_array_equal(np.sort(perm), identity)
    if slab:
        with np.load(OUT/'events.npz') as f:
            background = f['reset']
        with np.load(OUT/'arc.npz') as f:
            original = f['thermal']
    age = np.repeat((sim.t-sim.world['therm'][c].astype(float))[:, None], len(cases)+1, axis=1)
    for start in range(240, -1, -10):
        with np.load(ROOT/f'history-{start:03d}.npz') as data:
            for step, r in enumerate(data['change'][::-1]):
                age = advance(age, r, sim.p)
                if slab:
                    age[background[start+9-step]] = 0.
                hit = reset[start+9-step]
                for j, perm in enumerate(cases.values(), 1):
                    age[hit[perm], j] = 0.
    for i, name in enumerate(('control', *cases)):
        sim.world['therm'][c] = sim.t-age[:, i]
        lab = np.full(len(c), np.nan)
        lab[c] = thickness_km(sim.t-sim.world['therm'][c], sim.p)
        if not i:
            np.testing.assert_array_equal(original, lab)
            continue
        stay = ~reset.any(0)[cases[name]]
        np.testing.assert_array_equal(original[c][stay], lab[c][stay])
        thick, _ = infer_aligned(sim, z)
        elev, sh, sea = settled(sim, thick)
        water = np.maximum(-elev, 0.)@g.area/1e9
        assert abs(water/1.335e9-1) < 1e-6
        err = rms(g, elev-z, land)
        print(name, 'RMS', err, 'sea on datum', sea, 'water', water, flush=True)
        np.savez_compressed(OUT/f'{name}.npz', crust=(thick+sh)/1000, thermal=lab, elevation=elev,
                            level=sea, water=water, rms=err)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--dated', action='store_true')
    group.add_argument('--strict', action='store_true')
    group.add_argument('--slab', action='store_true')
    run(**vars(parser.parse_args()))
