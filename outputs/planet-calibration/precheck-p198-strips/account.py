"""Check effective settings, matched starts and achieved margin extension in the strip comparison."""
import json
from pathlib import Path
import sys

import numpy as np

from planet_earth.reference import ice_mask
from planet_grid.sphere_graph import CubeSphere
from planet_grid.paths import OUTPUTS
from scripts.earth_drift import snapshot
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p195-trapping'))
from paired import identical
from pairs import heights

RULES = [('exact', 'any'), ('exact', 'breakup'), ('coupled', 'breakup'), ('exact', 'reserve'),
         ('coupled', 'any')]


def settings(row):
    p = row['params_effective'].copy()
    assert p['threads'] == 2 and p['water_volume_km3'] == 1335000000
    switches = (p.pop('lake_fill_rule'), p.pop('backarc_strip', 'any'))
    return p, switches


def account(record, total):
    assert record['n'] == 217 and record['years'] == 250 and len(record['series']) == 251
    # simulate_plates divides *every* erosion_totals entry by 1e9.
    last = record['series'][-1]
    budget = last['erosion_totals_km3']
    v = budget['backarc_stretched_m3']
    booked = last['crust_ledger_km3']['backarc']
    np.testing.assert_allclose(v, booked, atol=0., rtol=1.e-6)
    expected = budget['backarc_expected_m2']/1.e3
    attempted = budget['backarc_area_m2']/1.e3
    placed = last['area_ledger_frac']['backarc']*total
    accepted = round(budget['backarc_steps']*1.e9)
    extra = record.get('margin_budget', {}).copy()
    missing = extra.pop('backarc_unfunded_sites', 0)
    print(record['seed'], settings(record)[1], accepted, missing, extra, flush=True)
    return [expected, attempted, placed, placed/expected, accepted, missing, v/1.e6, abs(booked/v-1.)]


def worlds(sw, earlier):
    graph = CubeSphere(217)
    with np.load(OUTPUTS/'planet-reference/earth-n217.npz') as ref:
        print('Earth. Raw and marine p50, p99', heights(graph, ref['elevation_m'].astype(float), ~ice_mask(graph)))
    arms = [sw/f'lake_fill_rule-{k}_backarc_strip-{s}' for k, s in RULES[:-1]]
    arms.append(earlier/'lake_fill_rule-coupled')
    totals, heights_by_arm = [], []
    for seed in range(1001, 1007):
        data = [json.loads((arm/f'seed{seed}/stats.json').read_text()) for arm in arms]
        base = settings(data[0])[0]
        assert [settings(r)[1] for r in data] == RULES
        assert all(settings(r)[0] == base and r['seed'] == seed for r in data)
        for arm in arms[1:]:
            identical([snapshot(p, seed, 250) for p in [arms[0], arm]])
        totals.append([account(r, graph.area.sum()/1.e12) for r in data])
        per_arm = []
        for arm in arms:
            readings = []
            for age in range(40, -1, -5):
                with np.load(snapshot(arm, seed, age)) as steps:
                    readings.append(heights(graph, steps['elevation_m'].astype(float), True))
            per_arm.append(readings)
        heights_by_arm.append(per_arm)
    v = np.asarray(totals)
    z = np.asarray(heights_by_arm)
    print('million km² expected, approved fronts, gained, achieved fraction, steps, cancelled sites, million km³, max fractional residual')
    for i, key in enumerate(RULES):
        print(key, v[:, i, :-1].mean(0).round(5), v[:, i, -1].max())
        print('total steps and cancelled sites', v[:, i, 4:6].sum(0).astype(int))
        if key[1] == 'any':
            assert (v[:, i, 5] == 0.).all()
        print('height p50, p99 raw and marine. Late', z[:, i].mean((0, 1)).round(2),
              'present', z[:, i, -1].mean(0).round(2))
    for left, right in [(0, 1), (1, 2), (4, 2), (0, 3), (1, 3)]:
        change = z[:, right]-z[:, left]
        for name, delta in (('late', change.mean(1)), ('present', change[:, -1])):
            print('ABCDL'[left]+'ABCDL'[right], name, 'mean', delta.mean(0).round(2),
                  'paired sd', delta.std(0, ddof=1).round(2), 'increases', (delta > 0).sum(0))
    print('D minus A. Late raw and marine p50, p99 per pair', (z[:, 3]-z[:, 0]).mean(1).round(2))


def earth(roots):
    assert len(roots) == len(RULES)
    info = [json.loads((p/'initial.json').read_text()) for p in roots]
    for expected, meta in zip(RULES, info, strict=True):
        changes = meta['changes']
        assert (changes.get('lake_fill_rule', 'exact'), changes.get('backarc_strip', 'any')) == expected
    assert settings(info[1])[0] == settings(info[2])[0] == settings(info[3])[0]
    for root in roots[1:]:
        identical([snapshot(p/'historical', 0, 250) for p in (roots[0], root)])
        for age in range(240, 0, -1):
            identical([p/f'stages/{age:03}.npz' for p in (roots[0], root)])
    for root in roots:
        free = json.loads((root/'historical/seed0/history.json').read_text())
        folder = 'complete' if root == roots[0] else 'forced'
        driven = [json.loads(s) for s in (root/folder/'history.jsonl').read_text().splitlines()]
        assert len(free['series']) == len(driven) == 251
        assert all(r['complete_host_search'] for r in driven[11:])
        if root in roots[1:4]:
            assert free['params_effective'] == driven[0]['params_effective']
        print(root.name, free.get('margin_budget', {}))
        for name, records in [('free', free['series']), ('prescribed', driven)]:
            minimum = min(records, key=lambda r: r['minimum'])
            high = max(records, key=lambda r: r['peak'])
            print(name, 'minimum, date, count < 1 m, high, date', minimum['minimum'], minimum['t'],
                  sum(r['minimum'] < 1. for r in records), high['peak'], high['t'])


if __name__ == '__main__':
    if sys.argv[1] == 'earth':
        earth([OUTPUTS/('earth-motion-'+s) for s in ('193', '198', '198-coupled', '198-reserve', '195')])
    else:
        worlds(*map(Path, sys.argv[1:]))
