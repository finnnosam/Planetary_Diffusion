"""Verified free replay. Trace newly claimed forearc columns and the late maximum."""
from contextlib import ExitStack
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from scripts import earth_forced, plate_checkpoint
from scripts.earth_drift import AGES, snapshot
from scripts.earth_replay import restored
from scripts.plate_origins import FIELDS, monitor, erosion_peak


class Local:
    def __init__(self, rho):
        self.rho = rho

    def deflection(self, mass):
        return mass/self.rho


def arc_extension(sim, extend, segments, near, distance, thick, remaining):
    out = extend(near, distance, thick, remaining)
    if not sim.backarc_steps:
        return out
    v = np.bincount(near[out < 0], weights=(-out*sim.g.area)[out < 0], minlength=sim.g.size)
    for i, f, volume in sim.backarc_steps:
        np.testing.assert_allclose(volume, v[i], rtol=1.e-9, atol=0.)
        k = sim.owner_slot[i]
        p = sim.plates[k]
        j = int(sim._claim_idx[k, f])
        h = volume/sim.g.area[j]
        segments.append(dict(t=int(sim.t), plate=p.id, site=j, start=i, front=f, h=h, volume=volume,
                             world_area=sim.g.area[f], area=sim.g.area[j]))
        if h < 1.:
            js = np.flatnonzero((near == i) & (out < 0))
            print('tiny supply', segments[-1],
                  [(int(u), float(thick[u]), float(remaining[u]), float(out[u])) for u in js])
    return out


def arc_strips(sim, strips, segments):
    byid = {p.id: p for p in sim.plates}
    rows = []
    for row in reversed(segments):
        if row['t'] != sim.t:
            break
        p = byid[row['plate']]
        j = row['site']
        row['already'] = bool(p.mask[j] and p.cont[j])
        row['base'] = float(p.thick[j]) if row['already'] else 0.
        rows.append(row)
    strips()
    for row in rows:
        p = byid[row['plate']]
        row['result'] = float(p.thick[row['site']])
    for pid, j in {(r['plate'], r['site']) for r in rows}:
        group = [r for r in rows if (r['plate'], r['site']) == (pid, j)]
        expect = group[0]['base']+sum(r['h'] for r in group)
        np.testing.assert_allclose(group[0]['result'], expect, rtol=1.e-6, atol=0.)
    return rows


def summarize(rows, breakup):
    unique = {(r['t'], r['plate'], r['site']): r for r in rows}
    new = [r for r in unique.values() if not r['already']]
    print('segments, sites, new', len(rows), len(unique), len(new),
          'min new', min((r['result'] for r in new), default=None),
          'below 1m', sum(r['result'] < 1. for r in new),
          'below breakup', sum(r['result'] < breakup for r in new),
          'area / total km²', sum(r['area'] for r in new if r['result'] < breakup)/1.e6,
          sum(r['area'] for r in new)/1.e6)


def surface(sim, st, prior, data):
    z = st['elevation_m']
    i = int(z.argmax())
    a = sim.p['rho_mantle']
    b = a-sim.p['rho_water']
    with patch.object(sim, 'sea_level', sim.loading_sea_level):
        np.testing.assert_allclose(sim.elevation(), z, rtol=0, atol=.005)
        bare = sim.elevation(sed=np.zeros_like(sim.world['sed']))
        with patch.object(sim, 'flex_dry', Local(a)), patch.object(sim, 'flex_wet', Local(b)):
            local = sim.elevation()
    print('peak', sim.t, i, 'z', z[i], 'prior', prior['elevation_m'][i],
          'plate', st['plate_id'][i], 'continent', st['continental'][i],
          'pre z', sim.z_last[i], 'before/after thickness',
          data['before'][i], data['thick'][i], st['crust_thickness_m'][i],
          'cover', data['sed'][i], st['sediment_m'][i], 'cut', data['change'][i],
          'bare, local', bare[i], local[i], 'nearby', z[sim.g.nbr[i]], flush=True)


def run(root, folder):
    out = root/folder
    out.mkdir(exist_ok=False)
    info = json.loads((root/'historical/seed0/history.json').read_text())
    sim, _ = restored(root, info['changes'], False)
    series, segments = info['series'], []
    extend, strips, erode = sim._backarc_extension, sim._backarc_strips, sim._erode

    def cut(th):
        if sim.t >= -3.:
            data.update(thick=th.copy(), before=sim.world['thick'].copy(), sed=sim.world['sed'].copy())
        result = erode(th)
        if sim.t >= -3.:
            data['change'] = result[0]
        return result

    for step, row in enumerate(series):
        age = 250-step
        data = {}
        if step:
            prior = st
            with ExitStack() as stack:
                stack.enter_context(patch.object(sim, '_backarc_extension',
                                                 lambda *a: arc_extension(sim, extend, segments, *a)))
                stack.enter_context(patch.object(sim, '_backarc_strips', lambda: arc_strips(sim, strips, segments)))
                stack.enter_context(patch.object(sim, '_erode', cut))
                sim.step()
        st = sim.state()
        checked = dict(**monitor(sim, st), **(erosion_peak(sim, st) if step else {}))
        assert checked == row, (age, checked, row)
        if age in AGES:
            with np.load(snapshot(root/'historical', 0, age)) as saved:
                for k in FIELDS:
                    np.testing.assert_array_equal(st[k], saved[k], err_msg=k)
            print('verified', age, 'minimum', row['minimum'], flush=True)
        if age in (100, 96, 92, 52, 10, 2, 1):
            plate_checkpoint._write(sim, out/f'restart-{age:03}.npz', earth_forced._identity(root))
        if row['minimum'] < 1.:
            i = int(st['crust_thickness_m'].argmin())
            donors = [(k, int(j), float(wt[n, cs[n] == j].sum())) for k, (ws, cs, wt) in sim._tent.items()
                      for n in np.flatnonzero(ws == i) for j in np.unique(cs[n, wt[n] > 0])]
            print('thin', age, i, st['plate_id'][i], donors, row['minimum'])
        if age <= 3:
            surface(sim, st, prior, data)
    assert len(series) == 251
    assert info['margin_budget'] == sim.margin_budget
    (out/'strips.json').write_text(json.dumps(segments, allow_nan=False))
    summarize(segments, sim.p['breakup_thick_m'])


if __name__ == '__main__':
    run(Path(sys.argv[1]), sys.argv[2])
