"""Replay pass 209 with two slab responses. Keep only summary data and hashes."""
import copy
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.paths import OUTPUTS
from planet_reviews.atlas_terrain import readings, reduce_grid
from planet_tectonics.mantle import measured_power_air_m2, placed_share
from planet_tectonics.mantle_flow import spectrum
from planet_tectonics.motion import YR_S
from scripts import plate_checkpoint
from scripts.earth_lowlands import LowlandPaths
from scripts.earth_relief import restore
from scripts.earth_replay import prescribe, rotations
from scripts.earth_windows import digest, water
from scripts.historical_start import Driven, historical

OUT = OUTPUTS/'earth-response-210'
ORDINARY = OUTPUTS/'earth-start-209'
PRIOR = OUTPUTS/'earth-start-210-prior'


def archive():
    with (OUTPUTS/'earth-windows-207/ledger-250/flow.csv').open() as f:
        rows = list(csv.DictReader(f))
    assert [int(r['age']) for r in rows] == list(range(250, -1, -1))
    raw = np.array([[float(r[f'l{k}']) for k in range(32)] for r in rows])
    target = np.r_[measured_power_air_m2(), 0.]*placed_share(31)
    measured = target*(raw > 0)
    bounded = np.minimum(raw, target)
    rms = lambda p: np.sqrt(p.sum(axis=-1)/(4*np.pi))
    np.testing.assert_allclose(rms(measured), [float(r['placed']) for r in rows], atol=1.e-6)
    last = int(np.where((bounded != measured).any(axis=1))[0][-1])
    print('Last difference at', 250-last, 'Ma. Late RMS', rms(bounded[-41:]).mean(),
          'largest one-step increase', np.diff(rms(bounded)).max(), flush=True)
    np.savez_compressed(OUT/'archive.npz', raw=raw, bounded=bounded, measured=measured)


def start(root, mode):
    prior = root/'slabs.npz' if root == PRIOR else None
    sim, meta = historical(root/'initial.npz', 0, dict(flow_power=mode), sim_class=Driven, slabs=prior)
    restore(root, sim)
    return sim, meta


def evaluate(root, mode):
    sim, meta = start(root, mode)
    tag = ('ordinary' if root == ORDINARY else 'inherited')+'-'+mode
    g = sim.g
    idx = equirect_nodes(g, 720)
    series = rotations(meta['initial_ids'])
    paths = LowlandPaths(sim)
    columns = digest({k: sim.world[k] for k in ('thick', 'sed', 'rock', 'therm', 'born', 'cont')})
    maps = None
    if root == ORDINARY:
        saved = root if mode == 'measured' else OUTPUTS/'earth-start-210-bounded'
        maps = np.load(saved/'prescribed.npy')

    def grid(z):
        return reduce_grid(z.astype(np.float32)[idx], 4)

    rows = []
    for i in range(11):
        if i:
            expected = prescribe(sim, series[i-1])
            sim.step()
            np.testing.assert_allclose([p.Q for p in sim.plates], expected, rtol=0, atol=1.e-8)
            paths.advance(sim)
        state = sim.state()
        f = sim.mantle.flow
        r = f.record
        np.testing.assert_allclose(r.total_mass()+r.exited_kg, r.deposited_kg, rtol=1.e-10)
        power = spectrum(f.H, f.lmax)*4*np.pi
        target = f.target_power*(f.raw_power > 0)
        wanted = np.minimum(target, f.raw_power) if mode == 'bounded' else target
        np.testing.assert_allclose(power, wanted, atol=1.e-12, rtol=1.e-10)
        drag = sim.p['basal_drag_pa_s_m']*(1+(sim.p['keel_drag_factor']-1)*sim.world['cont'])
        stress = drag[:, None]*f.placed_velocity()/YR_S
        z = sim._surface[1]
        assert np.isfinite(z).all() and np.isfinite(stress).all()
        m = grid(z)
        if maps is not None:
            np.testing.assert_array_equal(m, maps[i])
        row = dict(age=250-i, sha=digest(state), median=readings(m)['raw']['median_m'],
                   peak=z.max(), water=water(sim), sea=sim.sea_level, raw=f.raw_power.tolist(),
                   power=power.tolist(), scale=f.scale.tolist(),
                   deep_kg=r.mass[r.z >= f.z_cut].sum(), deep_count=int((r.z >= f.z_cut).sum()),
                   traction_pa=np.sqrt(np.average((stress**2).sum(axis=1), weights=g.area)),
                   rms=np.sqrt(np.average(f.h_air**2, weights=g.area)))
        if root == ORDINARY and i >= 4:
            # Hold the arrival columns and loading datum still. Re-solve only the surface and ocean.
            frozen = copy.copy(sim)
            frozen.sea_level = sim.loading_sea_level
            np.testing.assert_array_equal(frozen.surface()[0], z)
            frozen.dyn = sim.mantle.swells(sim.t)
            bare, _, sea = frozen.surface()
            np.testing.assert_allclose(np.maximum(-bare, 0.)@g.area/1e9, row['water'], rtol=1.e-7)
            row.update(median_effect=row['median']-readings(grid(bare))['raw']['median_m'],
                       sea_effect=sim.sea_level-sea)
        rows.append(row)
        if i == 3 and root == ORDINARY:
            with TemporaryDirectory(dir=OUT) as tmp:
                path = Path(tmp)/'restart-247.npz'
                plate_checkpoint._write(sim, path, 'pass210')
                fresh, _ = start(root, mode)
                restart = plate_checkpoint._read(path, g.n, sim.seed, 2, 'pass210', fresh)
                assert digest(restart.state()) == row['sha']
        if i >= 4 and root == ORDINARY:
            prescribe(restart, series[i-1])
            restart.step()
            assert digest(restart.state()) == row['sha']
        print(tag, 250-i, 'RMS', round(row['rms'], 2), 'median', round(row['median'], 2),
              'traction Pa', round(row['traction_pa'], 1), flush=True)
    result = dict(columns=columns, series=rows, lowlands=paths.finish(sim, OUT, tag))
    (OUT/f'{tag}.json').write_text(json.dumps(result, allow_nan=False))
    return result


def compare(a, b, ordinary):
    assert a['columns'] == b['columns']
    for i, (x, y) in enumerate(zip(a['series'], b['series'], strict=True)):
        if ordinary and i < 4:
            assert x['sha'] == y['sha']
        if i <= (4 if ordinary else 0):
            np.testing.assert_array_equal(x['raw'], y['raw'])
            assert x['deep_kg'] == y['deep_kg']
        assert y['peak'] <= max(8850., x['peak'])
    if ordinary:
        x, y = a['series'][4], b['series'][4]
        assert abs(y['median_effect']) <= .1*abs(x['median_effect'])
        effect = [row.get('median_effect', 0.) for row in b['series']]
        assert np.abs(np.diff(effect)).max() < abs(x['median_effect'])


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True)
    archive()
    with ProcessPoolExecutor(2) as pool:
        for root in (ORDINARY, PRIOR):
            jobs = [pool.submit(evaluate, root, mode) for mode in ('measured', 'bounded')]
            compare(*(job.result() for job in jobs), root == ORDINARY)
