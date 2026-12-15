"""Offline, linked map and event profiles for verified prescribed Earth experiments.

Run python -m scripts.earth_window_view after the pass 207 replays. Maps use
the original material addresses in every arm. The PALEOMAP 0 Ma footprint
is a sampling mask, never a terrain input to the simulation.
"""
import argparse
import base64
import csv
import json
from pathlib import Path

import numpy as np

from planet_grid.fields import nearest_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import marine_surface
from scripts.earth_event_atlas import BOXES, coords, low, largest, save
from scripts.earth_window_branch import departure
from scripts.earth_window_floor import metrics
from scripts.earth_window_read import Regions
from scripts.earth_windows import OUT, ROOT

# One marker per causal comparison. Only branches with a verified output can
# appear. In particular there is no interpolation between snapshots.
BASINS = {
    'Australia': ('Australia', -27),
    'Amazon': ('Amazon', -4),
    'Parana': ('Paraná–Chaco', -28),
    'Europe': ('European Plain', 52),
    'Tibet': ('India & Tibet', 85),
}
BOUNDS = {**BOXES, 'Tibet': (73, 96, 23, 40)}
CASES = {
    'floor-parent-200': ('Keep the parent grid', 200, 0,
        'Preserve the parent grid at a plate birth. Keep the retiring ocean plate on the successor’s motion.'),
    'support-240-fixed': ('Hold early support in place', 240, 210,
        'Hold the uncertain support map fixed in space at its 240 Ma value. Keep motion, slabs, and hot spots active.'),
    'support-240-701': ('Carry early support with Gondwana', 240, 210,
        'Move the 240 Ma support pattern with the main Gondwana plate. This isolates travel across that pattern.'),
    'support-240-Europe': ('Carry early support with Europe', 240, 210,
        'Move the 240 Ma support pattern with the European sites’ main host. This isolates travel across that pattern.'),
    'support-30-fixed': ('Hold late support in place', 30, 0,
        'Hold the uncertain support map at its 30 Ma value in the mantle frame. Keep motion, slabs and hot spots active.'),
    'support-30-801': ('Carry late support with Australia', 30, 0,
        'Move the same 30 Ma support pattern with Australia. The effect of plate motion remains in the original simulation.'),
    'support-30-201': ('Carry late support with South America', 30, 0,
        'Move the same 30 Ma support pattern with South America. This isolates travel across that pattern.'),
    'phase-material-150-refined': ('Collision timing · 150 Ma', 150, 138,
        'Thicken the lithosphere on receipt of the actual material credit.'),
    'phase-material-30': ('Collision timing · 30 Ma', 30, 0,
        'Repeat the receiving-column change over the final 30 million years.'),
    'phase-material-250': ('Collision timing · full history', 250, 0,
        'Apply the change when each crustal column actually receives its new material, for the entire history.'),
    'plume-103-hold': ('Swell retained for one step', 103, 100,
        'Hold the departing hot spot’s vertical support for one extra step. Leave erupted rock unchanged.'),
    'plume-103-integrate': ('Terminal volcanic output', 103, 100,
        'Include the last fraction of the hot spot’s lifetime in erupted volume. End the swell on schedule.'),
    'cohorts-130-rigid': ('Ocean age at grid gaps', 130, 110,
        'Continue prior ocean ages only at gaps that would exist without relative motion.'),
    'water-51-continuous': ('Continuous water load', 51, 0,
        'Water loads only the submerged portion of each displacement. The prescribed forces stay the same.'),
    'water-130-continuous': ('Continuous load · 130 Ma', 130, 110,
        'Start the same water response at 130 Ma to measure the first sustained Australian loss.'),
    'water-240-continuous': ('Continuous load · 240 Ma', 240, 210,
        'Start the same water response at 240 Ma to measure the early rise of the European Plain.'),
    'water-51-elastic': ('Water and plate bending · 51 Ma', 51, 0,
        'Calculate the same mantle stress and water load on a bending plate. Allow neighbouring cells to interact.'),
    'water-130-elastic': ('Water and plate bending · 130 Ma', 130, 110,
        'Test the response of the bending plate during the first sustained inundation in Australia.'),
    'water-240-elastic': ('Water and plate bending · 240 Ma', 240, 210,
        'Check how much of the early European rise survives an elastic water response.'),
    'route-51-control-bed-4': ('Update the river bed · 51 Ma', 51, 0,
        'Recalculate the ground, water load and sea during routing after every quarter of a million years.'),
    'route-51-continuous-bed-4': ('Update the bed with continuous loading', 51, 0,
        'Use both continuous water loading and the more frequent bed updates. Compare the individual changes above.'),
    'motion-90': ('Closest reconstructed velocity', 90, 0,
        'Assign deforming network cells to a local rigid rotation closer to the reconstructed velocity.'),
    'additive-30': ('Independent collision deposits', 30, 0,
        'Let deposits from separate collision sites overlap without taking area from one another.'),
    'prior-inversion': ('Initial crust · mean support', 250, 0,
        'Fit the initial crust using the mean uncertain support. Restore the original support even on the first map.'),
    'prior-cover': ('Initial sediment · mean support', 250, 0,
        'Assign the initial sediment using mean support. Keep the actual support for the crust fit and every later step.'),
    'prior-both': ('Initial crust and sediment · mean support', 250, 0,
        'Use mean support for both initial sediment and crust. Restore the original forcing at 250 Ma.'),
    'prior-pairs': ('Initial crust · six paired fits', 250, 0,
        'Average the crust inferred with three equal and opposite support pairs. Use the original forcing from 250 Ma.'),
    'prior-top': ('Initial sediment · ancient relief', 250, 0,
        'Assign the same sediment distribution using reconstructed relief before fitting the starting crust.'),
}
DATES = (250, 240, 230, 225, 217, 210, 200, 199, 190, 165, 150, 146, 145, 141, 140, 138,
         130, 129, 128, 125, 123, 115, 114, 110, 103, 102, 101, 100, 90, 80, 70, 60,
         51, 50, 40, 30, 25, 22, 21, 20, 15, 10, 5, 0)


def pack(values, dtype='<i2'):
    return base64.b64encode(np.asarray(values, dtype=dtype).tobytes()).decode('ascii')


def metre(z):
    """Display at one metre, preserving classifications at each break."""
    y = np.rint(z)
    for cut in (-500, -200, 0, 200, 500, 1000, 2000):
        y[(z > cut) & (y == cut)] += 1
    y[(z < 4000) & (y == 4000)] -= 1
    if np.max(np.abs(y)) > 32767:
        raise ValueError('Height outside the map encoding')
    return y.astype('<i2')


def atlas_pixels(reg, region, resolution=10):
    """Lookup for a fixed modern coordinate. The map displays native cells."""
    west, east, south, north = BOUNDS[region]
    width, height = int((east-west)*resolution), int((north-south)*resolution)
    x = np.radians(west + (np.arange(width)+.5)/resolution)
    y = np.radians(north - (np.arange(height)+.5)/resolution)
    u, v = np.meshgrid(x, y)
    xyz = np.column_stack(((np.cos(v)*np.cos(u)).ravel(),
                           (np.cos(v)*np.sin(u)).ravel(), np.sin(v).ravel()))
    lookup = np.full(reg.g.size, -1, dtype=int)
    lookup[reg.paths['modern']] = np.arange(len(reg.ref))
    mask = reg.masks[region]
    pixels = lookup[nearest_nodes(reg.g, xyz)]
    return dict(bounds=BOUNDS[region], label=BASINS[region][0], section=BASINS[region][1],
                width=width, height=height, cells=pack(pixels), total=reg.a[mask].sum(),
                mean=np.average(reg.ref[mask], weights=reg.a[mask]))


def from_file(path, sea=None):
    with np.load(path, allow_pickle=False) as d:
        if sea is None:
            sea = d['sea']
        return d['elevation_m'].astype(float), float(sea)


def original(t):
    for path in (OUT/'floor-control-250', ROOT/'forced', OUT/'plume-103-control',
                 OUT/'cohorts-130-control', OUT/'peak-control-133-trace', OUT/'phase-control-150'):
        src = path/f'{t:03}.npz'
        if src.exists():
            if path == ROOT/'forced':
                rows = (OUT/'floor-control-250/log.jsonl').read_text().splitlines()
                record = json.loads(rows[250-t])
                assert record['t'] == -t
                return from_file(src, record['sea'])
            return from_file(src)
    # Only a handful of 1 Myr departures have no public save.
    sim, _, _ = departure(t)
    return sim._surface[1], sim.sea_level


def history_table(name):
    folder = OUT/name
    f = folder/'depth.csv'
    is_depth = f.exists()
    result = {region: [] for region in BASINS}
    with (f if is_depth else folder/'regions.csv').open() as stream:
        for row in csv.DictReader(stream):
            if row['region'] not in result or row.get('fixed') == '1':
                continue
            def value(k):
                return round(float(row[k]), 4)

            result[row['region']].append([int(row['age']), value('z'), value('sea'),
                                          value('wet' if is_depth else 'raw_wet'), value('area')])
    for values in result.values():
        values.sort(reverse=True)
    return result


def sediment_feedback(partial=False):
    """Separate a one-off change on frozen columns from the actual forward result."""
    folder = OUT/'work-51'
    if partial and not (folder/'work.csv').is_file():
        return {}
    result = {region: {} for region in BASINS if region != 'Tibet'}
    with (folder/'work.csv').open() as stream:
        for r in csv.DictReader(stream):
            if r['focus'] == 'all' and r['region'] in result:
                result[r['region']][int(r['age'])] = {
                    k: round(float(r[k]), 5) for k in ('sunk', 'gained', 'falling', 'sediment', 'remainder')}
    with (folder/'shadows.csv').open() as stream:
        for r in csv.DictReader(stream):
            if r['case'] == 'frozen' and r['region'] in result:
                result[r['region']][int(r['age'])].update({
                    k: round(float(r[k]), 5) for k in ('wet', 'z', 'frozen', 'km3')})
    if not partial:
        assert all(set(x) == set(range(51)) for x in result.values())
    return result


def surface(reg, name, t, field, table):
    z, sea = field
    w = reg.paths['world'][t]
    v = z[w]
    marine = marine_surface(z, reg.g)[0][w]
    live = reg.paths['key'][t] >= 0
    view = metre(v)
    view[~live] = -32768
    summaries = {}
    for key in BASINS:
        mask = reg.masks[key] & live
        a = reg.a[mask]
        vals = metrics(v[mask], a, reg.ref[mask])
        selected = v >= 4000 if key == 'Tibet' else low(v)
        on_map = np.zeros(reg.g.size, bool)
        on_map[reg.paths['modern'][mask & selected]] = True
        vals.update(connected=largest(reg.g, reg.g.area/1.e12, on_map),
                    retained=reg.a[mask & selected].sum(),
                    marine=a[marine[mask] <= 0].sum(), peak=v[mask].max())
        table.append(dict(arm=name, age=t, region=key, sea=sea, **vals))
        summaries[key] = {k: round(float(vals[k]), 5) for k in
                          ('area', 'z', 'wet', 'marine', 'retained', 'connected', 'peak', 'mae', 'km3')}
    return dict(sea=round(sea, 4), z=pack(view), stats=summaries)


def build(out, partial=False):
    g = CubeSphere(217)
    reg = Regions(g)
    mod = reg.paths['modern']
    lon, lat = coords(g.xyz[mod])
    w, e, s, n = BOUNDS['Tibet']
    reg.masks['Tibet'] = ((lon >= w) & (lon < e) & (lat >= s) & (lat < n) & (reg.ref >= 4000))
    assert len(mod) < 32768 and len(mod) == len(np.unique(mod))
    payload = dict(regions={k: atlas_pixels(reg, k) for k in BASINS}, ref=pack(metre(reg.ref)),
                   timeline=history_table('floor-control-250'), control={}, cases={}, coordinates={},
                   feedback=sediment_feedback(partial))
    for key, (title, begin, end, description) in CASES.items():
        folder = OUT/key
        if partial and not (folder/'regions.csv').is_file():
            continue
        if not (folder/'regions.csv').is_file():
            raise ValueError(f'Incomplete experiment {folder}')
        payload['cases'][key] = dict(title=title, begin=begin, end=end, description=description,
                                     initial=key.startswith('prior-'), frames={}, timeline=history_table(key))
    rows = []
    for t in DATES:
        if partial and t in (146, 141, 138, 103):
            continue
        x, y = coords(g.xyz[reg.paths['world'][t]])
        payload['coordinates'][t] = pack(np.rint(np.column_stack((x, y))*100))
        field = original(t)
        control = surface(reg, 'control', t, field, rows)
        payload['control'][t] = control
        for name, branch in payload['cases'].items():
            path = OUT/name/f'{t:03}.npz'
            if t == branch['begin'] and not branch['initial']:
                if path.exists():
                    saved, _ = from_file(path)
                    np.testing.assert_allclose(saved, field[0], rtol=0, atol=.001)
                branch['frames'][t] = None
            elif path.exists() and t <= branch['begin']:
                branch['frames'][t] = surface(reg, name, t, from_file(path), rows)
        print('Read', t, 'Ma', flush=True)
    # Agreement between independently sampled maps and the original timeline.
    lookup = {(r['arm'], r['region'], r['age']): r for r in rows}
    for arm, case in [('control', payload), *payload['cases'].items()]:
        if arm != 'control' and not partial:
            assert {case['begin'], case['end']} <= case['frames'].keys(), arm
        for name, series in case['timeline'].items():
            for t, z, sea, area, size in series:
                shared = arm != 'control' and t == case['begin'] and not case['initial']
                key = 'control' if shared else arm
                row = lookup.get((key, name, t))
                if row:
                    np.testing.assert_allclose([z, sea, area, size], [row['z'], row['sea'], row['wet'], row['area']],
                                               rtol=0, atol=.001, err_msg=f'{arm} {name} {t} Ma')
    text = Path(__file__).with_suffix('.html').read_text(encoding='utf-8')
    assert text.count('__DATA__') == 1
    out.write_text(text.replace('__DATA__', json.dumps(payload, separators=(',', ':'), allow_nan=False)),
                   encoding='utf-8')
    save(out.with_suffix('.csv'), rows)
    print(out, len(rows), 'regional comparisons', flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=OUT/'index.html')
    parser.add_argument('--partial', action='store_true', help='Build only completed comparisons')
    args = parser.parse_args()
    build(args.out, args.partial)
