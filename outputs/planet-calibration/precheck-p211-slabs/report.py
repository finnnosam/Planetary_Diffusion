"""Audit the paired prescriptions and build an offline synchronized atlas."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import readings, reduce_grid
from scripts.earth_drift import AGES
from scripts.earth_event_atlas import endpoint
from scripts.earth_history import COLORS, LINK, encode, read_earth
from scripts.earth_motion import METRICS, coverage, integrity, submerged
from run import OUT, digest

MODES = ('measured', 'bounded', 'physical')


def rows(path, until):
    series = [json.loads(x) for x in path.read_text().splitlines()[:251-until]]
    assert len(series) == 251-until
    return series


def source_stats(series, start):
    window = series[251-start:]
    prior = series[250-start]['deposited']
    data = dict(input_kg=window[-1]['deposited']-prior)
    if window[-1]['supply']:
        sums = {k: sum(r['supply'][k] for r in window) for k in window[-1]['supply']}
        np.testing.assert_allclose(sums['supplied_kg'], data['input_kg'], rtol=1.e-10)
        data.update(sums, matched_pct=100*sums['matched_kg']/sums['removed_kg'])
    return data


def check(root, until):
    log = rows(root/'forced/history.jsonl', until)
    response = rows(root/'response.jsonl', until)
    p = log[0]['params_effective']
    assert p['flow_power'] == root.name
    a = [r['age'] for r in response]
    assert a == list(range(250, until-1, -1)) == [-x['t'] for x in log]
    np.testing.assert_allclose([r['water'] for r in response], p['water_volume_km3'], rtol=1.e-7)
    if root.name == 'physical':
        np.testing.assert_allclose([r['raw_rms'] for r in response], [r['rms'] for r in response],
                                   rtol=2.e-4, atol=1.e-8)
        for prev, row in zip(response, response[1:]):
            s = row['supply']
            assert s['matched'] == s['last_free']+s['first_hidden']+s['at_removal'] <= s['removed']
            assert 0 <= s['supplied_kg'] <= s['matched_kg']*(1+1.e-12) <= s['removed_kg']*(1+1.e-12)
            np.testing.assert_allclose(prev['deposited']+s['supplied_kg'], row['deposited'], rtol=1.e-12)
    details = {}
    if not until:
        late = [r['rms'] for r in response[-41:]]
        details = dict(integrity=integrity(log), coverage=coverage(log), late_rms=np.mean(late),
                       late_min=min(late), late_max=max(late), first=next(x for x in response if x['rms'] > 0),
                       supply={t: source_stats(response, t) for t in (250, 100, 40)},
                       flow=json.loads((root/'flow.json').read_text()))
    return log, response, details


def build(until):
    ages = [t for t in AGES if t >= until]
    g = CubeSphere(217)
    index = equirect_nodes(g, 720)
    terrain, frames, summaries, history = {}, {}, {}, {}
    original = None
    for mode in ('earth', *MODES):
        root = OUT/mode
        frames[mode], terrain[mode] = [], {}
        if mode != 'earth':
            log, response, summaries[mode] = check(root, until)
            history[mode] = [dict(age=r['age'], rms=r['rms'], sea=row['sea'], peak=row['peak'],
                                  raw=r['raw_rms'], kg=r['deposited']/1.e21) for r, row in zip(response, log)]
            changes = [(x.get('reference_plates'), x.get('network_pct'), x.get('created'),
                        [v[0] for v in x.get('retired', [])])
                       for x in log]
            # The raw solver omits the calibrated-only flow_power_raw_m2 diagnostic.
            # Check all saved initial fields and early elevation maps in common.
            with np.load(root/'forced/250.npz') as data:
                initial = digest(dict(data))
            prefix = digest({str(i): np.load(root/f'forced/prefix{i}.npy') for i in range(4)})
            identity = (initial, prefix, changes,
                        {k: v for k, v in log[0]['params_effective'].items() if k != 'flow_power'})
            if original is None:
                original = identity
            else:
                assert identity == original, 'Different initialization or prescribed stages'
        for age in ages:
            highlight = fraction = None
            if mode == 'earth':
                z = read_earth(age)
            else:
                path = root/f'forced/{age:03}.npz'
                with np.load(path) as d:
                    assert d['time_myr'] == -age
                    z = reduce_grid(d['elevation_m'][index], 4)
                highlight, fraction = submerged(path, index, g.area)
            row = readings(z)
            terrain[mode][age] = row
            frames[mode].append(dict(map=encode(z), wet=highlight, submerged=fraction, raw=row['raw']))
    if not until:
        endpoint(g, {m: OUT/m/'forced/000.npz' for m in MODES}, OUT)
        dates = [t for t in ages if t <= 240 and t % 10 == 0]
        for m in MODES:
            summaries[m]['mean_abs_error'] = {
                kind: {k: np.mean([abs(terrain[m][t][kind][k]-terrain['earth'][t][kind][k]) for t in dates])
                       for k in METRICS} for kind in ('raw', 'marine')}
        (OUT/'metrics.json').write_text(json.dumps(dict(stats=summaries, terrain=terrain), indent=2, allow_nan=False))
        with (OUT/'endpoint.csv').open() as f:
            regions = [row for row in csv.DictReader(f) if row['scale'] == 'native' and row['mode'] == 'raw']
    else:
        regions = []
    payload = dict(ages=ages, frames=frames, history=history, colors=COLORS, regions=regions,
                   summary=summaries['physical'])
    template = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    page = template.replace('@@LINK@@', LINK).replace('@@DATA@@', json.dumps(payload, allow_nan=False))
    path = OUT/('preview.html' if until else 'index.html')
    path.write_text(page, encoding='utf8')
    print(path, len(ages), 'map dates', len(history['physical']), 'steps including start')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--until', type=int, default=0, choices=AGES)
    build(parser.parse_args().until)
