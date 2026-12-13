"""Frozen residual-field redraws with the same slabs, swell history and water-loading mask."""
import argparse
import json

import numpy as np

from planet_grid.fields import spectrum_field
from planet_tectonics.mantle import measured_power_air_m2, placed_share
from planet_reviews.geography import wmedian
from earth_trace import OUT, ROOT, restored
from frozen import load, masks


def components(sim, age):
    with np.load(OUT/'run'/f'surface{age:03}.npz') as d:
        air = d['air']
    m = sim.mantle
    for t in range(-249, 1-age):
        m.advance(float(t), 1.)
    swell = m.swells(-age)
    rm, rw = sim.p['rho_mantle'], sim.p['rho_water']
    factor = rm/(rm-rw)
    wet = abs(sim.dyn-(factor*air+swell)) < abs(sim.dyn-(air+swell))
    amp = np.where(wet, factor, 1.)
    np.testing.assert_allclose(amp*air+swell, sim.dyn, rtol=0, atol=1e-8)
    if age > 210:
        raise ValueError('Only use after the initial handover')
    residual = m._knots_at(m.unplaced, -age)
    return amp*residual, sim.dyn-amp*residual, amp


def experiment(age):
    sim, _ = restored(ROOT, None, True)
    load(sim, age)
    residual, other, amp = components(sim, age)
    x, y, z = sim.g.xyz.T
    lat, lon = np.degrees(np.arcsin(z)), np.degrees(np.arctan2(y, x))
    region = (lat > -30) & (lat < -20) & (lon > 120) & (lon < 145)
    areas = masks(sim)
    areas['box'] = region
    a = sim.g.area

    def read(field):
        sim.dyn = field
        surface, _, level = sim.surface()
        result = dict(sea=level, land=100*a[surface > 0].sum()/a.sum())
        for name, mask in areas.items():
            result[name] = dict(submerged=100*np.average(surface[mask] <= 0, weights=a[mask]),
                                deep=100*np.average(surface[mask] < -500, weights=a[mask]),
                                elevation=wmedian(surface[mask], a[mask]))
        return result

    result = dict(original=read(sim.dyn), no_residual=read(other), draws=[],
                  box_cont_pct=100*np.average(sim.world['cont'][region], weights=a[region]))
    for name, field in [('residual', residual), ('slabs_plus_swells', other)]:
        result[name] = wmedian(field[region], a[region])
    power = measured_power_air_m2()
    power *= 1.-placed_share(len(power)-1)
    for i in range(16):
        rng = np.random.default_rng([sim.seed, 174, i])
        result['draws'].append(read(other+amp*spectrum_field(sim.g.xyz, power, rng)))
    (OUT/f'redraw{age}.json').write_text(json.dumps(result, allow_nan=False, indent=2))
    for name in ('cont','interior','box'):
        vals = [r[name]['submerged'] for r in result['draws']]
        print(name, 'original', result['original'][name], 'no residual', result['no_residual'][name],
              'redraw wet %', np.percentile(vals, [0, 50, 100]), 'over half', sum(v > 50 for v in vals))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('age', type=int, default=0, nargs='?')
    experiment(parser.parse_args().age)
