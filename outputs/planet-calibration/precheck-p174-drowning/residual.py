"""Hold the unplaced component or use the conditional slab signal in the historical start."""
from concurrent.futures import ProcessPoolExecutor
import json

import numpy as np

from planet_reviews.atlas_terrain import readings
from scripts.earth_forced import drive, prescribe, restored, rotations
from scripts.earth_history import read_earth, equirect_nodes, reduce_grid
from scripts.earth_motion import METRICS
from scripts.earth_relief import infer, install
from scripts.earth_start import comparison, start_warnings
from scripts.plate_origins import monitor, FIELDS
from earth_trace import original_return, ROOT, OUT

NAMES = ('inherited', 'held', 'slabs')
DATES = (240, 230, 220, 210)


def make(kind):
    sim, meta = restored(ROOT/'warm', None, True)
    m = sim.mantle
    fit = json.loads((ROOT/'warm/initial.json').read_text())['relief']
    if kind == 'held':
        fixed = m._knots_at(m.unplaced, sim.t)
        before = m.air(sim.t)
        m.air = lambda t: m.flow.h_air+fixed
        np.testing.assert_array_equal(before, m.air(sim.t))
    elif kind == 'slabs':
        # Use the original warm pre-inversion columns and sediment as the prior.
        from scripts.historical_start import historical, Driven
        sim, meta = historical(ROOT/'warm/initial.npz', 0, sim_class=Driven,
                               slabs=ROOT/'warm/slabs.npz', slabs_only=True)
        thick, fit = infer(sim, read_earth(250), spatial=True)
        install(sim, thick, fit['sea_m'])
    elif kind != 'inherited':
        raise ValueError(kind)
    return sim, meta, fit


@original_return()
def run(kind):
    sim, meta, fit = make(kind)
    idx = equirect_nodes(sim.g, 720)
    short = rotations(meta['initial_ids'])
    hosts = dict(zip(meta['initial_ids'], sim.plates, strict=True))
    prefix = np.load(ROOT/'warm/prescribed.npy')
    series, maps = {}, {}
    initial = {k: sim.state()[k] for k in FIELDS}
    for step in range(41):
        age = 250-step
        if 0 < step <= 10:
            expected = prescribe(sim, short[step-1])
            sim.step()
            np.testing.assert_allclose([p.Q for p in sim.plates], expected, atol=1e-8, rtol=0)
        elif step > 10:
            hosts, _ = drive(sim, hosts, ROOT/'stages', age+1)
        st = sim.state()
        z = reduce_grid(st['elevation_m'][idx], 4)
        if kind == 'inherited' and step <= 10:
            np.testing.assert_array_equal(z, prefix[step])
        if not step:
            warnings = start_warnings(comparison(read_earth(250), z)['1'], fit)
        r = sim.mantle.flow.record
        np.testing.assert_allclose(r.total_mass()+r.exited_kg, r.deposited_kg, rtol=1e-10)
        series[age] = dict(**monitor(sim, st), **readings(z), sea=float(st['sea_level_m']))
        maps[str(age)] = z
        if not step%5:
            print(kind, age, round(series[age]['raw']['median_m']), warnings, flush=True)
    np.savez_compressed(OUT/f'{kind}.npz', **maps)
    result = dict(warnings=warnings, fit=fit, series=series)
    (OUT/f'{kind}.json').write_text(json.dumps(result, allow_nan=False, indent=2))
    return initial


def score():
    data = {k: json.loads((OUT/f'{k}.json').read_text())['series'] for k in NAMES}
    atlas = json.loads((ROOT/'comparison/metrics.json').read_text())['terrain']['1']
    for kind in ('raw', 'marine'):
        print(kind, *METRICS)
        for key in NAMES:
            rows = data[key]
            err = [np.mean([abs(rows[str(t)][kind][metric]-atlas[str(t)][0][kind][metric])
                             for t in DATES]) for metric in METRICS]
            print(key, *np.round(err, 2))


if __name__ == '__main__':
    with ProcessPoolExecutor(3) as pool:
        a, b, c = pool.map(run, NAMES)
    for k in FIELDS:
        np.testing.assert_array_equal(a[k], b[k], err_msg=k)
    score()
