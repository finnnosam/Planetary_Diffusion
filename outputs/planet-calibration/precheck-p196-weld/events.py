"""Paired retirement interventions. Only the volume shares change."""
from pathlib import Path
from unittest.mock import patch
import json
import sys

import numpy as np

from scripts import earth_forced as d
from balance import balance

CASES = [(130, 128), (85, 83), (51, 50)]


def observe(sim, small, k, j, old):
    g = sim.g
    read = np.bincount(j, weights=g.area[k], minlength=g.size)
    read[~small.cont] = 0.
    owned = sim.owner[sim._forward_nodes(small)] == small.id
    donors = ((read > 0) | owned) & small.mask & small.cont
    if not donors.any():
        return {}
    fields = np.column_stack([getattr(small, key) for key in old]).astype(float)
    updated, diag = balance(g, read, donors, fields)
    mass = np.sum(fields[donors]*g.area[donors, None], axis=0)
    nearest = np.column_stack(list(old.values()))
    for v in [nearest, updated]:
        np.testing.assert_allclose(read@v, mass, rtol=1.e-9)
    diag.update(start=float(fields[donors, 0].max()), former=float(nearest[:, 0].max()),
                balanced=float(updated[:, 0].max()))
    return dict(diag=diag, columns=dict(zip(old, updated.T, strict=True)))


def path(root, folder, age, stop, changed):
    steps = []
    drive = d.drive

    def take(sim, hosts, stage, t):
        shares, merge, erode = sim._merge_shares, sim.merge, sim._erode
        changes = []
        record = dict(arrival=t-1, changes=changes)
        steps.append(record)
        volume = sim.continental_volume()
        sed = sim.continental_sediment_volume()

        def welded(big, small):
            changes.append(dict(src=small.id, dst=big.id))
            merge(big, small)
            changes[-1]['result'] = float(big.thick[big.mask].max())

        def allocate(small, k, j, free, big):
            old, live = shares(small, k, j, free, big)
            result = observe(sim, small, k, j, old)
            if result:
                changes[-1].update(result['diag'])
                if changed:
                    return result['columns'], live
            return old, live

        def surface(th):
            cut, deposit = erode(th)
            z = sim.z_last
            area = sim.g.area
            record.update(high=float(z.max()), node=int(z.argmax()), cut=float(-cut.min()),
                          eroded=float(-np.minimum(cut, 0.)@area/1.e9),
                          excess=float(np.maximum(z-8850., 0.)@area/1.e9))
            return cut, deposit

        with patch.object(sim, 'merge', welded), patch.object(sim, '_merge_shares', allocate), \
                patch.object(sim, '_erode', surface):
            new, stats = drive(sim, hosts, stage, t)
        st = sim.state()
        record.update(peak=float(st['elevation_m'].max()), minimum=float(st['crust_thickness_m'].min()),
                      crust=abs(stats['crust_delta_km3']*1e9/volume),
                      sediment=abs(stats['sediment_delta_km3']*1e9/sed),
                      mismatch=stats['mismatch_pct'])
        assert max(record['crust'], record['sediment']) < 1.e-6
        assert record['minimum'] > 0
        print(t-1, 'balanced' if changed else 'nearest', 'peak in, cut, out, excess, erosion',
              *[round(record[k], 1) for k in ['high', 'cut', 'peak', 'excess', 'eroded']], flush=True)
        for c in changes:
            if 'former' in c and c['former'] > 90000.:
                print('large weld', c)
        return new, stats

    if not changed:
        with patch.object(d, 'drive', take):
            d.verify(root, folder, age, stop)
    else:
        sim, hosts = d.resume(root, age, folder)
        for t in range(age, stop, -1):
            hosts, _ = take(sim, hosts, root/'stages', t)
    return steps


def measure(root, folder, cases, tag):
    out = Path(__file__).with_name(tag+'.json')
    series = []
    for age, stop in cases:
        item = [path(root, folder, age, stop, mode) for mode in (False, True)]
        series.append(item)
        out.write_text(json.dumps(series, allow_nan=False))
        a, b = item
        for k in ['high', 'peak', 'cut', 'excess', 'eroded']:
            fn = max if k in ('high', 'peak', 'cut') else sum
            print(age, k, *[round(fn(r[k] for r in arm), 2) for arm in item])
        for rows in [a, b]:
            for row in rows:
                print('arrival', row['arrival'], 'max residual', max(row['crust'], row['sediment']))
    joins = [c for a, b in series for r in a for c in r['changes'] if 'area' in c]
    area = sum(c['area'] for c in joins)
    print('area, disconnected km²', area, sum(c['isolated'] for c in joins))
    print('nearest vs balanced mean travel km', *[sum(c['area']*c[k] for c in joins)/area
                                                  for k in ('nearest', 'travel')])


if __name__ == '__main__':
    measure(Path(sys.argv[1]), sys.argv[2], CASES, sys.argv[3])
