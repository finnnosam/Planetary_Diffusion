"""Compare controlled full histories against the pass 211 controls and pass 212 reference."""
import argparse
import base64
from io import BytesIO
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
import pygplates as pg

from branch import ROOT, OUT, Edges, CubeSphere, compare, near, reference, scores, write, forced
from planet_grid.fields import equirect_nodes
from planet_reviews.atlas_terrain import readings, reduce_grid, weights
from scripts.earth_event_atlas import endpoint
from scripts.earth_motion import integrity, coverage
from scripts.earth_frame import atlas_path, comparison_maps, reference_rotation
from scripts.earth_history import AGES, COLORS, LINK, encode, read_earth
from scripts.earth_relief import sample
from scripts.historical_start import reconstruction

MODES = ('measured', 'physical')
TRIAL = 'contacts-214'


def line_map(e, ix, distances=None):
    # Dual grid segments, same central meridian and scale as the terrain maps.
    canvas = Image.new('P', (1440, 720))
    canvas.putpalette(bytes.fromhex('eef4f3 126662 d38918 bd323b 324764'))
    draw = ImageDraw.Draw(canvas)
    colors = np.full(len(ix), 4) if distances is None else 1+np.searchsorted([100, 250], distances)
    for (a, b, c, d), color in zip(e.lines[ix], colors, strict=True):
        x, y, u, v = (180+a)*4, (90-b)*4, (180+c)*4, (90-d)*4
        if abs(x-u) > 720:
            x, u = x+1440*(x < 720), u+1440*(u < 720)
            draw.line((x-1440, y, u-1440, v), int(color), 3)
        draw.line((x, y, u, v), int(color), 3)
    buffer = BytesIO()
    canvas.save(buffer, format='PNG', bits=4)
    return base64.b64encode(buffer.getvalue()).decode()


def history(mode):
    root = ROOT/mode
    old = [json.loads(line) for line in (root/'response.jsonl').read_text().splitlines()]
    new = json.loads((root/TRIAL/'response.json').read_text())
    assert [r['hash'] for r in old[:11]] == [r['hash'] for r in new[:11]]
    result = {}
    for folder, response in [('forced', old), (TRIAL, new)]:
        log = [json.loads(line) for line in (root/folder/'history.jsonl').read_text().splitlines()]
        assert [r['age'] for r in response] == list(range(250, -1, -1))
        checks = integrity(log)
        stages = [(r.get('reference_plates'), r.get('network_pct'), r.get('created'),
                   [x[0] for x in r.get('retired', [])]) for r in log]
        if folder == 'forced':
            identity = stages, log[0]['params_effective']
        else:
            assert identity == (stages, log[0]['params_effective'])
        stats = dict(peak=checks['peak_m'], peak_ma=-max(log, key=lambda r:r['peak'])['t'],
                     pre=checks['before_erosion'], minimum=checks['min_m'], coverage=coverage(log),
                     deposited=response[-1]['deposited'], rms_40=np.mean([r['rms'] for r in response[-41:]]))
        if mode == 'physical':
            for key in ('matched_kg', 'supplied_kg', 'removed_kg'):
                stats[key] = sum(r['supply'].get(key, 0) for r in response)
            np.testing.assert_allclose(stats['supplied_kg'], stats['deposited'], rtol=1.e-10)
            stats['matched_pct'] = 100*stats['matched_kg']/stats['removed_kg']
        result[folder] = stats
    return result


def run(ages):
    OUT.mkdir(exist_ok=True)
    g = CubeSphere(217)
    e = Edges(g)
    idx = equirect_nodes(g, 720)
    area = np.broadcast_to(weights(180), (180, 360))
    m, _ = reconstruction()
    p = pg.RotationModel(str(atlas_path('africa')/'PALEOMAP_PlateModel.rot'))
    x, y = np.radians(np.meshgrid(np.arange(-179.5,180.), np.arange(89.5,-90.,-1)))
    points = np.stack([np.cos(y)*np.cos(x), np.cos(y)*np.sin(x), np.sin(y)], -1).reshape(-1, 3)
    earth = [read_earth(t) for t in ages]
    data, contacts, geography = [], [], []
    for t, raw, (aligned, angle) in zip(ages, earth, comparison_maps(ages, earth), strict=True):
        inverse = sample(raw, points@reference_rotation(m, p, t)).reshape(raw.shape) if t else raw
        if not t:
            np.testing.assert_array_equal(raw, aligned)
        target, _, lines = reference(g, t)
        prior = forced.load_stage(ROOT/'measured/stages', t+1, g)[0] if t < 240 else target
        departure = e.mid[e.trace(prior)]
        src = e.trace(target)
        frame = dict(age=t, raw=encode(raw), aligned=encode(aligned), angle=angle, ref=line_map(e, src))
        for mode in MODES:
            item = frame[mode] = {}
            for name, folder in [('previous','forced'), ('trial',TRIAL)]:
                with np.load(ROOT/mode/f'{folder}/{t:03}.npz') as f:
                    assert f['time_myr'] == -t
                    z = reduce_grid(f['elevation_m'][idx], 4)
                    motion = f['plate_id']
                    if name == 'trial':
                        material = f['material_plate_id'] if t < 240 else motion
                dry = z > 0
                row = dict(age=t, mode=mode, run=name, angle=angle)
                for kind, ref in [('raw',raw), ('aligned',aligned), ('inverse',inverse)]:
                    land = ref > 0
                    row[kind] = 200*area[dry & land].sum()/(area[land].sum()+area[dry].sum())
                for kind, metrics in readings(z).items():
                    for key in ('land_pct','median_m','above_1km_pct_land'):
                        row[kind+'_'+key] = metrics[key]
                geography.append(row)
                item[name] = dict(terrain=encode(z), **row)
                labels = [(name, motion)]
                if name == 'trial':
                    labels.append(('material', material))
                    item['material'] = {}
                for field, ids in labels:
                    score = compare(e, g, target, ids)
                    ix = e.trace(ids)
                    dist = near(g, e.mid[ix], e.mid[src])
                    both = (dist > 250) & (near(g, e.mid[ix], departure) > 250)
                    extra = dict(far_both_pct=100*e.km[ix[both]].sum()/e.km[ix].sum() if t < 240 else '',
                                 **scores(lines[:,3], near(g, lines[:,:3], e.mid[ix]), 'source'))
                    contacts.append(dict(age=t, mode=mode, run=field, **score, **extra))
                    item[field].update(lines=line_map(e, ix, dist), **score)
        print(t, round(angle,2), *(round(frame['measured'][k]['sim_within250'],2)
                                  for k in ('previous', 'trial', 'material')), flush=True)
        data.append(frame)
    complete = ages == AGES
    if complete:
        endpoint(g, {mode+'_'+name:ROOT/mode/folder/'000.npz' for mode in MODES
                     for name, folder in [('previous','forced'), ('trial',TRIAL)]}, OUT)
        write('contacts.csv', contacts)
        write('geography.csv', geography)
        summary = {mode:history(mode) for mode in MODES}
        (OUT/'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False))
    page = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    payload = json.dumps(dict(frames=data, colors=COLORS), allow_nan=False, separators=(',', ':'))
    (OUT/('index.html' if complete else 'preview.html')).write_text(
        page.replace('@@DATA@@', payload).replace('@@LINK@@', LINK), encoding='utf8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--preview', action='store_true')
    run([200,190,150] if parser.parse_args().preview else AGES)
