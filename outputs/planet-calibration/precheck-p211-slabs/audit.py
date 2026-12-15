"""Apply the predeclared same-pair test to the archived 666,142 plate-cell losses."""
from functools import lru_cache

import numpy as np

from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.slab_supply import match_trenches
from scripts.earth_event_atlas import save


@lru_cache(12)
def record(age):
    path = OUTPUTS/f'earth-mantle-207/removed-250/{age:03}.npz'
    if age > 250 or not path.exists():
        return {}
    with np.load(path) as d:
        return dict(d)


def main():
    g = CubeSphere(217)
    rows = []
    for age in range(249, -1, -1):
        e = record(age)
        if 'kg' not in e:
            continue
        mass = e['kg']
        distances = np.full((3, len(mass)), np.inf)
        reach = np.zeros_like(distances)
        for n, (address, epochs) in enumerate(zip(('previous', 'start', 'node'),
                                                 (e['first']+1, e['first'], np.full(len(mass), age)))):
            for epoch in np.unique(epochs):
                d = record(int(epoch))
                if 'cell' not in d:
                    continue
                sel = np.flatnonzero(epochs == epoch)
                assert (d['speed'] > 0.).all() and (np.linalg.norm(d['dirn'], axis=1) > 0.).all()
                _, distances[n, sel], reach[n, sel] = match_trenches(
                    g, e[address][sel], e['down'][sel], e['over'][sel],
                    d['cell'], d['owner'], d['other'], d['speed'], 1.)
        found = distances <= reach
        ok = found.any(0)
        use = found.argmax(0)
        km = np.where(ok, distances[use, np.arange(len(mass))]/1.e3, 0.)
        rows.append(dict(age=age, count=len(mass), kg=mass.sum(), located=mass[ok].sum(),
                         early=mass[found[:2].any(0)].sum(), previous=mass[found[0]].sum(),
                         first=mass[found[1]].sum(), removal=mass[found[2]].sum(),
                         twice=mass[(distances <= 2*reach).any(0)].sum(),
                         long=mass[e['under'] > 4].sum(), distant=(km*mass).sum()))
    assert sum(x['count'] for x in rows) == 666142
    save(OUTPUTS/'earth-response-211/matching.csv', rows)
    for years in (250, 100, 40):
        totals = {k: sum(x[k] for x in rows if x['age'] < years) for k in rows[0]}
        print(years, totals['kg'], {k: round(totals[k]/totals['kg'], 4) for k in list(totals)[3:-1]},
              'mean km', totals['distant']/totals['located'])


if __name__ == '__main__':
    main()
