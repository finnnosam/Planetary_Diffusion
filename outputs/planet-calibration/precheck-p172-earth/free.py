"""Paired ten-step release of the historical controls. Run with PYTHONPATH=."""
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.paths import OUTPUTS
from planet_reviews.atlas_terrain import readings, reduce_grid
from scripts.earth_drift import snapshot
from scripts.earth_history import read_earth, turnover
from scripts.earth_relief import infer, install
from scripts.historical_start import historical
from scripts.plate_origins import ROOT, FIELDS, monitor

OUT = OUTPUTS/'earth-checks-172'


def run(kind):
    sim, _ = historical(ROOT/'initial.npz', 0)
    idx = equirect_nodes(sim.g, 720)
    info = {}
    if kind != 'old':
        before = sim.state()
        table = sim.plate_table()
        thick, info = infer(sim, read_earth(250), drainage=kind == 'spill', spatial=kind == 'map')
        install(sim, thick, info['sea_m'])
        after = sim.state()
        for k in ('continental', 'plate_id', 'sediment_m', 'sediment_rock_m', 'ocean_age_myr',
                  'lithosphere_age_myr', 'crust_age_myr'):
            np.testing.assert_array_equal(after[k], before[k])
        ocean = ~after['continental']
        np.testing.assert_array_equal(after['crust_thickness_m'][ocean], before['crust_thickness_m'][ocean])
        assert table == sim.plate_table()
        info['repeat_m'] = abs(sim.surface()[0]-sim._surface[1]).max()
    rows, maps = [], []
    for step in range(11):
        if step:
            sim.step()
        st = sim.state()
        if kind == 'old' and step in (0, 10):
            with np.load(snapshot(ROOT/'historical', 0, 250-step)) as f:
                for k in FIELDS:
                    np.testing.assert_array_equal(st[k], f[k])
        m = reduce_grid(st['elevation_m'][idx], 4)
        maps.append(m)
        row = dict(**monitor(sim, st), sea=float(st['sea_level_m']), turnover=turnover(maps[0] > 0, m > 0),
                   **{str(k): readings(reduce_grid(m, k)) for k in (1, 3)})
        rows.append(row)
        r = row['1']['raw']
        print(kind, step, *(round(r[k], 2) for k in ('land_pct', 'median_m', 'above_1km_pct_land',
              'dry_step_m', 'enclosed', 'small_pct_land')), round(r['enclosed_km2']/1e6, 2),
              round(row['turnover'], 1), round(row['peak']), flush=True)
    (OUT/f'{kind}.json').write_text(json.dumps(dict(info=info, rows=rows), indent=2, allow_nan=False))
    np.save(OUT/f'{kind}.npy', maps)


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True)
    import sys
    with ProcessPoolExecutor(3) as pool:
        list(pool.map(run, sys.argv[1:] or ['old', 'rank', 'spill', 'map']))
