"""Verify saved stages against all public fields. Separate the final flow by degree and depth."""
import argparse
import copy
import json
from pathlib import Path
import sys

import numpy as np

from planet_grid.paths import DATA
from planet_tectonics import mantle_flow as mf
from scripts.earth_windows import digest, water
from scripts.earth_event_atlas import boxes, coords, low, references
from run import OUT, forced


def correlation(a, b, weights):
    x = a-np.average(a, weights=weights)
    y = b-np.average(b, weights=weights)
    return float(np.sum(weights*x*y)/np.sqrt(np.sum(weights*x*x)*np.sum(weights*y*y)))


def surface_effect(sim):
    frozen = copy.copy(sim)
    frozen.sea_level = sim.loading_sea_level
    z = sim._surface[1]
    np.testing.assert_array_equal(frozen.surface()[0], z)
    frozen.dyn = sim.mantle.swells(sim.t)
    bare, _, sea = frozen.surface()
    g = sim.g
    np.testing.assert_allclose(np.maximum(-bare, 0.)@g.area/1.e9, sim.p['water_volume_km3'], rtol=1.e-7)
    result = dict(sea_effect=sim.sea_level-sea)
    ref = references(g)
    for name, region in boxes(*coords(g.xyz)).items():
        m = region & low(ref)
        area = g.area[m]
        result[name] = dict(height_effect=np.average(z[m]-bare[m], weights=area),
                            flooded_pct=100*np.average(z[m] <= 0, weights=area),
                            without_pct=100*np.average(bare[m] <= 0, weights=area))
    return result


def depth_response(f, radius, loads, raw):
    # Depth intervals can reinforce or cancel. Each result is a separate solve.
    depths = (radius-f.radii)/1.e3
    parts = {}
    for name, low, high in (('upper', 300., 660.), ('mid', 660., 1500.), ('deep', 1500., 2850.)):
        d = (depths >= low) & (depths < high)
        h = f.kernels.surface(np.where(d[:, None], loads, 0.))[0]/f.rho_m
        parts[name] = dict(raw_rms=np.sqrt(mf.spectrum(h, f.lmax).sum()),
                           raw_without=np.sqrt(mf.spectrum(raw-h, f.lmax).sum()))
    return parts


def inspect(sim):
    f, g = sim.mantle.flow, sim.g
    loads = f.record.layer_loads(f.z_cut, len(f.radii), g.radius, f.lmax, f.nthreads, f.factor)
    raw = f.kernels.surface(loads)[0]/f.rho_m
    if f.target_power is None:
        np.testing.assert_array_equal(f.H, raw)
        np.testing.assert_array_equal(f.placed_velocity(), f.v_xyz)
    result = depth_response(f, g.radius, loads, raw)
    rms = lambda a: float(np.sqrt(mf.spectrum(a, f.lmax).sum()))
    result.update(raw_rms=rms(raw), rms=rms(f.H), degree_rms=np.sqrt(mf.spectrum(f.H, f.lmax)).tolist())
    if sim.t != 0.:
        return result

    sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'precheck-p101-degree'))
    from degree_split import holdt

    ref = holdt(g, 'degree_1_to_30.grd')
    lat = np.degrees(np.arcsin(g.xyz[:, 2]))
    lon = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
    crust = np.loadtxt(DATA/'crust1/crsthk.xyz')[:, 2].reshape(180, 360)
    ocean = crust[(90-lat).astype(int).clip(0, 179), (180+lon).astype(int).clip(0, 359)] < 20
    degree = mf.alm_l(f.lmax)
    field = mf.synthesis(np.where(degree <= 30, f.H, 0.), f.lmax, g.xyz)
    result.update(holdt_corr=correlation(field[ocean], ref[ocean], g.area[ocean]), surface=surface_effect(sim))
    if f.target_power is None:
        archive = Path(__file__).resolve().parent.parent
        with np.load(archive/'precheck-p50-geoid/e3_loads.npz') as data:
            np.testing.assert_allclose(data['radii'], f.radii)
            e3_loads = data['loads_0']*f.factor[:, None]
        e3 = f.kernels.surface(e3_loads)[0]/f.rho_m
        with np.load(archive/'precheck-p101-degree/e3_thermo_H.npz') as data:
            rel = np.linalg.norm(data['H']-e3)/np.linalg.norm(data['H'])
            assert rel < 1.e-6
        reference = mf.synthesis(np.where(degree <= 30, e3, 0.), f.lmax, g.xyz)
        result['e3'] = dict(rms=rms(e3), relative_error=rel,
                            holdt_corr=correlation(reference[ocean], ref[ocean], g.area[ocean]),
                            model_corr=correlation(reference[ocean], field[ocean], g.area[ocean]))
        result['e3'].update(depth_response(f, g.radius, e3_loads, e3))
    return result


def verify(mode, age, until):
    root = OUT/mode
    records = [json.loads(row) for row in (root/'response.jsonl').read_text().splitlines()]
    def check(sim, hosts, state):
        t = int(-sim.t)
        row = records[250-t]
        assert t == row['age'] and digest(state) == row['hash']
        assert row['supply'] == getattr(sim, 'slab_supply', {})
        np.testing.assert_allclose(water(sim), row['water'], rtol=1.e-12)
        if t == 0 or (t == age and t in (200, 40)):
            info = inspect(sim)
            np.testing.assert_allclose(info['rms'], row['rms'], rtol=2.e-4)
            print(mode, t, 'Ma, m RMS', info['rms'], 'ocean correlation', info.get('holdt_corr'))
            name = 'flow.json' if t == 0 else f'flow-{t}.json'
            (root/name).write_text(json.dumps(info, indent=2, allow_nan=False))
    forced.verify(root, 'forced', age, until, observe=check)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('mode')
    parser.add_argument('age', type=int)
    parser.add_argument('until', type=int)
    args = parser.parse_args()
    verify(args.mode, args.age, args.until)
