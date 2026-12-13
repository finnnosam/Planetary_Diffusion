"""Secondary modern sensitivity. Leave regional crust measurements out of all three fits."""
import json

import numpy as np

from planet_earth.crust1 import C1, crust1_cell
from planet_earth.reference import ice_mask
from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.isostasy import _solid_thickness
from planet_tectonics.lithosphere import _hoggard_on, age_of_thickness, thickness_km
from scripts.earth_relief import infer_aligned
from predict import OUT, rms, settled, setup


def main():
    OUT.mkdir(exist_ok=True)
    g = CubeSphere(217)
    sim, z, _ = setup(g)
    sim.dyn = np.zeros_like(z)
    w, p = sim.world, sim.p
    c = w['cont']
    land = c & (z > 0) & ~ice_mask(g)
    assert p['lith_frame'] == 'lamb'
    lat = np.degrees(np.arcsin(g.xyz[:, 2]))
    lon = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
    lab = _hoggard_on(g, lat, lon, DATA)[c]
    bulk = 1000*np.loadtxt(C1/'sedthk.xyz')[:, 2][crust1_cell(g)[c]]
    assert np.isfinite(lab).all() and np.min(lab) > 0 and np.min(bulk) >= 0
    age = age_of_thickness(lab, p)
    matched = np.isclose(thickness_km(age, p), lab)
    print('LAB within frame', np.average(matched, weights=g.area[c]), flush=True)
    solid = _solid_thickness(bulk, p['phi0_continent'], p['compaction_c_continent_per_km'])
    therm0, sed0 = w['therm'][c], w['sed'][c]
    info, predictions = {}, {}
    for name in ('thermal', 'sediment', 'both'):
        w['therm'][c] = therm0 if name == 'sediment' else sim.t-age
        w['sed'][c] = sed0 if name == 'thermal' else solid
        thick, fit = infer_aligned(sim, z)
        elev, sh, level = settled(sim, thick)
        water = np.maximum(-elev, 0.)@g.area/1e9
        assert abs(water/1.335e9-1) < 1e-6
        if name != 'thermal':
            np.testing.assert_allclose(sh[c], bulk, atol=.1, rtol=1e-4)
        fit.update(land_rms_m=rms(g, elev-z, land), level_m=level, water_km3=float(water))
        print(name, fit, flush=True)
        info[name] = fit
        predictions[name] = (thick+sh)/1000
    np.savez_compressed(OUT/'columns.npz', **predictions)
    (OUT/'columns.json').write_text(json.dumps(info, indent=2, allow_nan=False), encoding='utf8')


if __name__ == '__main__':
    main()
