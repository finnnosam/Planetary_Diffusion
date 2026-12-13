"""Replay the thermal response of continental columns without applying any modern LAB observations."""
import json

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.lithosphere import age_of_thickness, thickness_km
from scripts.earth_relief import infer_aligned
from track_columns import ROOT, setup
from predict import OUT, settled, rms


def shift(xyz):
    lat = np.floor(np.degrees(np.arcsin(xyz[:, 2]))).astype(int)
    lon = np.arctan2(xyz[:, 1], xyz[:, 0])
    ix = np.lexsort((lon, lat))
    perm = ix.copy()
    for row in np.split(ix, np.flatnonzero(np.diff(lat[ix]))+1):
        perm[row] = np.roll(row, len(row)//2)
    np.testing.assert_array_equal(np.sort(perm), np.arange(len(ix)))
    return perm


def advance(age, change, p):
    age = age+1.
    used = abs(change) > 1e-10
    # One Myr of cooling followed by pure shear. Each site may have several prior ages.
    factor = np.exp(change[used]).reshape((-1,)+(1,)*(age.ndim-1))
    age[used] = age_of_thickness(thickness_km(age[used], p)*factor, p)
    return age


def replay(g, idx, age, p):
    a = np.full(3, 999.)
    sample = advance(a, np.log([.9, 1., 1.1]), p)
    np.testing.assert_allclose(thickness_km(sample, p), thickness_km(1000., p)*np.array([.9, 1., 1.1]))
    perm = shift(g.xyz[idx])
    placed, shifted = age.copy(), age.copy()
    gaps = np.zeros(len(idx), int)
    strain = np.zeros_like(age)
    total = np.zeros_like(age)
    for start in range(240, -1, -10):
        with np.load(ROOT/f'history-{start:03d}.npz') as f:
            np.testing.assert_array_equal(idx, f['ix'])
            network, change = f['network'], f['change']
            gaps += f['gaps'][:10].sum(axis=0)
            assert not ((abs(change) > 1e-10) & ~(network[1:] | network[:-1])).any()
        for r in change[::-1]:
            placed = advance(placed, r, p)
            shifted = advance(shifted, r[perm], p)
            strain += abs(r)
            total += r
    rigid = strain <= 1e-10
    np.testing.assert_allclose(placed[rigid], age[rigid]+250.)
    return dict(zero=age, cooling=age+250., placed=placed, shifted=shifted), dict(
        gaps=gaps, strain=strain, net=total)


def main():
    g = CubeSphere(217)
    sim, z, _ = setup(g)
    sim.dyn = np.zeros_like(z)
    c = sim.world['cont']
    with np.load(OUT/'predictions.npz') as old:
        np.testing.assert_array_equal(z, old['z'])
        land = old['land']
        zero = old['zero']
    age = sim.t-sim.world['therm'][c].astype(float)
    ages, tracking = replay(g, np.flatnonzero(c), age, sim.p)
    print('gaps, ever strained', (tracking['gaps'] > 0).sum(), (tracking['strain'] > 1e-10).sum(), flush=True)
    fields = dict(land=land, cont=c, z=z)
    for k, v in tracking.items():
        fields[k] = np.zeros(g.size, dtype=v.dtype)
        fields[k][c] = v
    for name, a in ages.items():
        sim.world['therm'][c] = sim.t-a
        fields[name] = np.full(g.size, np.nan)
        fields[name][c] = thickness_km(sim.t-sim.world['therm'][c], sim.p)
        thick, fit = infer_aligned(sim, z)
        elev, sh, sea = settled(sim, thick)
        water = np.maximum(-elev, 0.)@g.area/1e9
        assert abs(water/1.335e9-1) < 1e-6
        crust = (thick+sh)/1000
        if name == 'zero':
            np.testing.assert_allclose(crust, zero, rtol=0, atol=1e-6)
        fit.update(land_rms_m=rms(g, elev-z, land), water_km3=float(water), level_m=sea)
        print(name, fit['land_rms_m'], 'm land RMS, water', water, flush=True)
        np.savez_compressed(ROOT/f'{name}.npz', crust=crust, elevation=elev, diagnostics=json.dumps(fit))
    np.savez_compressed(ROOT/'thermal.npz', **fields)


if __name__ == '__main__':
    main()
