"""Full-field, frozen-geometry surface diagnostics. Requires earth_trace.py outputs."""
import argparse
import json

import numpy as np

from planet_landscape.graph_landscape import distance_to
from planet_reviews.geography import wmedian
from planet_tectonics.lithosphere import elevation_term
from earth_trace import OUT, ROOT, DATES, restored

LATE = (40, 30, 20, 10, 0)
CASES = ('actual', 'fixed_sea', 'no_dyn', 'no_thermal', 'no_both', 'restore_thin', 'no_sed')


def load(sim, age):
    with np.load(OUT/'run'/f'surface{age:03}.npz') as d:
        sim.world = {k: d[k] for k in ('cont', 'thick', 'sed', 'therm', 'born')}
        sim.t, sim.dyn = float(d['t']), d['dyn']
        sim.sea_level = float(d['loading'])
        z, _, level = sim.surface()
        np.testing.assert_allclose(z, d['z'], atol=.01, rtol=0)
        assert sim.t == -age and abs(level-float(d['sea'])) < .01
        return level, float(np.max(abs(z-d['z'])))


def solve(sim, name, initial_sea, settle=False):
    w = sim.world
    c = w['cont']
    dyn, lith, loading = sim.dyn, sim.p['lithosphere'], sim.sea_level
    try:
        if name in ('no_dyn', 'no_both'):
            sim.dyn = np.zeros_like(dyn)
        if name in ('no_thermal', 'no_both'):
            sim.p['lithosphere'] = 'none'
        th = w['thick']
        sed = w['sed']
        if name == 'restore_thin':
            th = np.where(c, np.maximum(th, sim.p['cont_ref_thick_m']), th)
        if name == 'no_sed':
            sed = np.where(c, 0., sed)
        for i in range(40):
            z, _, level = sim.surface(th, sed)
            if not settle or abs(level-sim.sea_level) < .05:
                break
            sim.sea_level = level
        else:
            raise ValueError(('Unsettled', sim.t, name, level))
        if name == 'fixed_sea':
            return z+(level-initial_sea), initial_sea
        return z, level
    finally:
        sim.p['lithosphere'], sim.dyn, sim.sea_level = lith, dyn, loading


def masks(sim):
    g = sim.g
    c = sim.world['cont']
    interior = c & (distance_to(~c, g.nbr, g.dist, 301e3) >= 300e3)
    return dict(cont=c, interior=interior, margin=c & ~interior)


def describe(sim, z, domains, columns=False):
    a, w = sim.g.area, sim.world
    total = a.sum()
    out = dict(land=100*a[z > 0].sum()/total)
    for name, mask in domains.items():
        size = a[mask].sum()
        sub, deep = mask & (z <= 0), mask & (z < -500)
        r = dict(area=100*size/total, wet=100*a[sub].sum()/total, deep=100*a[deep].sum()/total,
                 wet_frac=100*a[sub].sum()/size, deep_frac=100*a[deep].sum()/size)
        if columns:
            r['columns'] = {}
            for label, use in [('all', mask), ('dry', mask & ~sub), ('deep', deep)]:
                if not use.any():
                    continue
                r['columns'][label] = dict(
                    thickness=wmedian(w['thick'][use], a[use]), sediment=wmedian(w['sed'][use], a[use]),
                    dyn=wmedian(sim.dyn[use], a[use]), z=wmedian(z[use], a[use]),
                    thermal=wmedian(elevation_term(sim.t-w['therm'][use], sim.p), a[use]),
                    thickness_mean=np.average(w['thick'][use], weights=a[use]))
            r['thickness_bins'] = [
                dict(bounds=[lo, hi], area=100*a[sel].sum()/total, deep=100*a[sel & deep].sum()/total)
                for lo, hi in zip((0, 20, 28, 32, 34, 38), (20, 28, 32, 34, 38, 200))
                for sel in [mask & (w['thick'] >= lo*1e3) & (w['thick'] < hi*1e3)]]
        out[name] = r
    return out


def summarize(data):
    for domain in ('cont', 'interior', 'margin'):
        print(domain, 'start, late mean, final. Area as percentage of globe')
        for key in ('wet', 'deep'):
            for case in CASES:
                def get(t):
                    return data[t][case][domain][key]
                print(key, case, *(round(v, 3) for v in (get(250), np.mean([get(t) for t in LATE]), get(0))))


def analyze(dates):
    sim, _ = restored(ROOT, None, True)
    initial, _ = load(sim, 250)
    results = {}
    for t in dates:
        level, error = load(sim, t)
        domains = masks(sim)
        record = dict(max_diff_m=error)
        for case in CASES:
            z, sea = solve(sim, case, initial)
            record[case] = dict(sea=sea, **describe(sim, z, domains, columns=case=='actual'))
        if t == 250 or t in LATE:
            record['settled'] = {}
            for case in CASES:
                z, sea = solve(sim, case, initial, settle=True)
                record['settled'][case] = dict(sea=sea, **describe(sim, z, domains))
        print(t, round(level, 2), 'wet fraction, deep area', *[round(record['actual'][k][j], 2)
              for k in ('cont', 'interior') for j in ('wet_frac', 'deep')], flush=True)
        results[t] = record
    full = all(t in results for t in (250, *LATE))
    (OUT/('frozen.json' if full else 'interim.json')).write_text(json.dumps(results, allow_nan=False, indent=2))
    if full:
        summarize(results)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('dates', type=int, nargs='*')
    analyze(parser.parse_args().dates or DATES)
