"""Frozen initial surfaces. Run from the repository root with PYTHONPATH=."""
from copy import copy
import json
from types import SimpleNamespace

import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.paths import OUTPUTS
from planet_landscape import graph_landscape as gl
from planet_reviews.atlas_terrain import grid, readings, reduce_grid, shoreline
from scripts.earth_history import read_earth
from scripts.earth_drift import snapshot
from scripts.historical_start import historical
from scripts.plate_origins import FIELDS, ROOT


def main():
    out = OUTPUTS/'earth-columns-171'
    out.mkdir(exist_ok=True)
    sim, _ = historical(ROOT/'initial.npz', 0)
    with np.load(snapshot(ROOT/'historical', 0, 250)) as d:
        for k in FIELDS:
            np.testing.assert_array_equal(sim.state()[k], d[k], err_msg=k)
    sim.sea_level = sim.loading_sea_level
    np.testing.assert_array_equal(sim.surface()[0], sim._surface[1])
    g, p, w = sim.g, sim.p, sim.world
    idx = equirect_nodes(g, 720)
    c, thick, sed = w['cont'], w['thick'], w['sed']
    mass_mean = lambda v: np.average(v[c], weights=g.area[c])
    taper = (p['cont_ref_thick_m']-28000)*np.clip(1-gl.distance_to(~c, g.nbr, g.dist)/200e3, 0., 1.)
    uniform = np.where(c, mass_mean(thick+taper)-taper, thick)
    rm, rw = p['rho_mantle'], p['rho_water']
    maps = {'Earth': read_earth(250)}
    levels = {}
    for name in ['start', 'no sediment', 'uniform sediment', 'uniform crust', 'no thermal',
                 'no dynamic', 'local', 'local no sediment', 'local uniform sediment']:
        s = copy(sim)
        s.p = p.copy()
        if name.startswith('local'):
            s.flex_dry = SimpleNamespace(deflection=lambda load: load/rm)
            s.flex_wet = SimpleNamespace(deflection=lambda load: load/(rm-rw))
        if name == 'no thermal':
            s.p['lithosphere'] = 'none'
        if name == 'no dynamic':
            s.dyn = np.zeros(g.size)
        cover = sed
        if name.endswith('sediment'):
            cover = np.where(c, mass_mean(sed) if 'uniform' in name else 0., sed)
        z, _, level = s.surface(uniform if name == 'uniform crust' else thick, cover)
        levels[name] = level
        maps[name] = reduce_grid(z.astype(np.float32)[idx], 4)
    print('Sea levels', levels)
    with np.load(OUTPUTS/'planet-reference/earth-n217.npz') as d:
        etopo = reduce_grid(d['elevation_m'][idx], 4)
    checks = {}
    for name, z in dict(**maps, datum=maps['start']+levels['start'], modern=read_earth(0), ETOPO=etopo).items():
        area = grid(len(z)).area.reshape(z.shape)
        wet = z <= 0
        checks[name] = dict(volume_km3=float(-z[wet]@area[wet]/1000),
                            depth_m=float(np.average(-z[wet], weights=area[wet])), **readings(z))
    (out/'controls.json').write_text(json.dumps(checks, indent=2, allow_nan=False))
    results = {}
    for k in [1, 3]:
        rows = results[k] = {}
        for name, z in maps.items():
            z = reduce_grid(z, k) if k > 1 else z
            row = rows[name] = readings(z)
            f = rows['Earth']['raw']['land_pct']/100
            shift = shoreline(z, f) if name != 'Earth' else 0.
            row.update(shift_m=shift, matched=readings(z-shift)['raw'])
        for key in ['raw', 'matched', 'marine']:
            print(k, key, 'land, median, >1km, step, islands, holes, small, share, enclosed, Mkm2')
            for name, row in rows.items():
                r = row[key]
                print(f"{name:24} {r['land_pct']:5.2f} {r['median_m']:4.0f} {r['above_1km_pct_land']:5.1f} "
                      f"{r['dry_step_m']:4.0f} {r['single_islands']:3} {r['single_holes']:3} "
                      f"{r['small_islands']:4} {r['small_pct_land']:5.2f} {r['enclosed']:4} {r['enclosed_km2']/1e6:6.2f}")
    (out/'columns.json').write_text(json.dumps(dict(levels=levels, readings=results), indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
