"""Decompose pass 192's changes on the saved columns. Run from root with PYTHONPATH=."""
import json
from pathlib import Path
import sys

import numpy as np

from basins import SW
from planet_landscape import graph_landscape as gl
from planet_tectonics.lithosphere import submerged_increment
from scripts.preview_surface import FrozenSurface

sys.path.insert(0, 'outputs/planet-calibration/precheck-p82-stepback')
import common as C

TERMS = ['z', 'airy', 'sed', 'thermal', 'dyn', 'load', 'bend', 'bulk']
BINS = [30, 35, 40]
REGIONS = ['all', 'margin', 'basin', 'high', 'other']


def maps(seed, arm):
    path = arm/f'seed{seed}'
    p = C.planet(seed, arm=arm)
    params, g = p['p'], p['g']
    with np.load(path/'snapshots/t+0000.0.npz') as d:
        snap = {key: d[key] for key in ['time_myr', 'continental', 'elevation_m', 'sea_level_m', 'sediment_m',
                                         'crust_thickness_m', 'ocean_age_myr', 'lithosphere_age_myr',
                                         'dynamic_topography_m']}
    ref = FrozenSurface(g, snap, params)
    s = json.loads((path/'stats.json').read_text())['present']['loading_sea_level_m']
    _, _, peak = ref.baseline(snap, s)
    z, _, sea = ref.surface()
    assert params['mantle_water_rule'] == 'lagged' and params['thermal_water_rule'] == 'below'
    assert params['water_load_rule'] == 'displaced'
    # Local plate limit. The initial basement is water-loaded, the whole
    # column moves to its local equilibrium and then the thermal term acts.
    rm, rw = params['rho_mantle'], params['rho_water']
    sed = p['sedc']+p['dens']
    dry = p['airy']+sed
    local = s+np.where(dry < s, (dry-s)*rm/(rm-rw), dry-s)
    local += p['dyn']
    local += submerged_increment(local-s, p['cterm'], params)
    fields = dict(z=z+sea, airy=p['airy'], sed=sed, thermal=p['cterm'], dyn=p['dyn'],
                  load=local-(dry+p['dyn']+p['cterm']), bend=z+sea-local, bulk=p['sh'])
    c = p['cont']
    np.testing.assert_allclose(sum(fields[k][c] for k in TERMS[1:-1]), fields['z'][c], atol=1e-7)

    class Local:
        def __init__(self, rho):
            self.rho = rho

        def deflection(self, mass):
            return mass/self.rho

    ref.flex_dry, ref.flex_wet = Local(rm), Local(rm-rw)
    y, _, level = ref.surface()
    np.testing.assert_allclose(local[c], (y+level)[c], atol=1e-6, rtol=0)
    m = gl.distance_to(~c, g.nbr, g.dist, 300e3) < 300e3
    ocean = gl.connected_ocean(z, z < -1500., g.nbr)
    filled = gl.priority_flood(z, ocean, np.zeros(g.size, bool), g.nbr, 0.)
    basin = ~m & (filled-z > gl.DEFAULTS['lake_tolerance'])
    high = ~m & ~basin & (z >= 1000)
    masks = [c, m, basin, high, ~(m | basin | high)]
    rows = []
    for lo in BINS:
        domain = c & (p['tot'] >= lo) & (p['tot'] < lo+5)
        for mask in masks:
            take = mask & domain
            a = g.area[take]
            rows.append([a.sum()/1e12]+[np.average(fields[k][take], weights=a) if take.any() else 0. for k in TERMS])
    return np.array(rows).reshape(len(BINS), len(masks), -1), peak


def main(paths):
    if len(paths) != 2:
        raise ValueError('Provide two development arm directories')
    rows, errors = zip(*(maps(seed, arm) for arm in paths for seed in range(1001, 1007)))
    a, b = np.array(rows).reshape(2, 6, len(BINS), len(REGIONS), -1)
    print('max snapshot reconstruction error', max(errors))
    # Product decomposition of area times mean height within each bin.
    print('area Mkm2', TERMS, '(m)')
    for i, lo in enumerate(BINS):
        x, y = a[:, i], b[:, i]
        print(lo, paths[0].name, x[:, 0].mean(0).round(2))
        print(lo, paths[1].name, y[:, 0].mean(0).round(2))
        print('paired sd', (y[:, 0]-x[:, 0]).std(axis=0, ddof=1).round(2))
        assert np.all(x[:, 1:, 0] > 0) and np.all(y[:, 1:, 0] > 0)
        wa, wb = x[:, 1:, 0:1]/x[:, :1, 0:1], y[:, 1:, 0:1]/y[:, :1, 0:1]
        area = (wb-wa)*(x[:, 1:, 1:]+y[:, 1:, 1:])/2
        shift = (wa+wb)*(y[:, 1:, 1:]-x[:, 1:, 1:])/2
        np.testing.assert_allclose((area+shift).sum(1), y[:, 0, 1:]-x[:, 0, 1:], atol=1e-7)
        print('change via region shares', area.sum(1).mean(0).round(2))
        print('change within regions  ', shift.sum(1).mean(0).round(2))
        for j, region in enumerate(REGIONS[1:]):
            print(region, 'area', *(np.array([x, y])[:, :, j+1, 0].mean(1).round(2)),
                  'contribution', (area+shift).mean(0)[j].round(2))
    wa, wb = [q[:, :, 0, 0]/q[:, :, 0, 0].sum(1, keepdims=True) for q in (a, b)]
    x, y = a[:, :, 0, 1], b[:, :, 0, 1]
    print('30-45 km, bin mix and within-bin changes (m)', ((wb-wa)*(x+y)/2).sum(1).mean(),
          ((wb+wa)*(y-x)/2).sum(1).mean())


if __name__ == '__main__':
    main(list(map(Path, sys.argv[1:])) or [SW/('lake_fill_rule-'+r) for r in ('linear', 'exact')])
