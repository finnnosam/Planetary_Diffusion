"""Compare four start conditions including two redraws of future mantle randomness."""
from concurrent.futures import ProcessPoolExecutor
import json
import shutil
import numpy as np
from planet_grid.fields import spectrum_field, equirect_nodes
from planet_tectonics.mantle import measured_power_air_m2, placed_share
from planet_reviews.atlas_terrain import reduce_grid
from scripts.earth_history import read_earth
from scripts.earth_start import comparison, start_warnings
from scripts.earth_relief import infer, save
from scripts.historical_start import historical
from scripts.plate_origins import monitor
from track import BASE, OUT, rotations, prescribe, restored

SLABS = BASE.parent/'earth-history-173'/'prehistory'/'slabs.npz'
NAMES = ('control','exchange','inherited','both')


def prepare(pair):
    name, mask = pair
    folder = OUT/name
    folder.mkdir()
    shutil.copyfile(BASE/mask/'initial.npz', folder/'initial.npz')
    shutil.copyfile(SLABS, folder/'slabs.npz')
    s, meta = historical(folder/'initial.npz', 0, slabs=folder/'slabs.npz')
    thick, fit = infer(s, read_earth(250), spatial=True)
    save(folder, thick, fit)
    if name == 'inherited':
        with np.load(SLABS.parents[1]/'warm'/'relief.npz') as d:
            np.testing.assert_array_equal(thick, d['thick'])
    else:
        meta['coast_fit'] = json.loads((BASE/'verified'/'initial.json').read_text())['coast_fit']
    (folder/'initial.json').write_text(json.dumps(dict(**meta, relief=fit, changes={}), indent=2))
    print(name, 'volume change', fit['volume_change_pct'], flush=True)


def redraw(m, draw, prior):
    # Only knots with nonzero influence after departure and before 240 Ma.
    # Without inherited slabs the independent remainder has zero weight at t0.
    start = m.air(-250.)
    pw = measured_power_air_m2()
    unplaced = pw*(1.-placed_share(len(pw)-1))
    i, = np.flatnonzero(m.knots_t == -250)
    def field(power, stream):
        return spectrum_field(m.g.xyz, power, np.random.default_rng([180,draw,stream]))
    if not prior:
        m.measured[i+1] = field(pw, 0)
        m.unplaced[i] = field(unplaced, 1)
    m.unplaced[i+1] = field(unplaced, 2)
    np.testing.assert_array_equal(start, m.air(-250.))


def branch(job):
    name, draw = job
    prior = name in ('inherited','both')
    root = (OUT if prior else BASE)/name
    s, meta = restored(root, None, True)
    if draw:
        redraw(s.mantle, draw, prior)
    stages = rotations(meta['initial_ids'])
    idx = equirect_nodes(s.g, 720)
    maps, checks = [], []
    for i in range(11):
        if i:
            expected = prescribe(s, stages[i-1])
            s.step()
            assert not s.events
            np.testing.assert_allclose([pl.Q for pl in s.plates], expected, atol=1e-8, rtol=0)
        st = s.state()
        row = monitor(s, st)
        volume = np.maximum(-s._surface[1], 0)@s.g.area/1e9
        np.testing.assert_allclose(volume, 1.335e9, rtol=1e-6)
        r = s.mantle.flow.record
        np.testing.assert_allclose(r.total_mass()+r.exited_kg, r.deposited_kg, rtol=1e-10)
        checks.append(dict(**row, sea=s.sea_level, water=volume))
        maps.append(reduce_grid(st['elevation_m'][idx], 4))
    if name == 'inherited' and draw == 0:
        np.testing.assert_array_equal(maps, np.load(SLABS.parents[1]/'warm'/'prescribed.npy'))
    prefix = OUT/f'{name}-{draw}'
    np.save(prefix.with_suffix('.npy'), maps)
    prefix.with_suffix('.json').write_text(json.dumps(checks, indent=2, allow_nan=False))
    print(name, draw, 'peak', max(x['peak'] for x in checks), 'minimum', min(x['minimum'] for x in checks), flush=True)


def evaluate():
    ref = {t:read_earth(t) for t in (250,245,240)}
    details = {}
    for name in NAMES:
        prior = name in ('inherited','both')
        root = (OUT if prior else BASE)/name
        fit = json.loads((root/'initial.json').read_text())['relief']
        data = details[name] = []
        for draw in range(3):
            source = OUT/f'{name}-{draw}' if prior or draw else root/'prescribed'
            maps = np.load(source.with_suffix('.npy'))
            checks = json.loads(source.with_suffix('.json').read_text())
            if not draw:
                first = maps[0]
            np.testing.assert_array_equal(first, maps[0])
            frames = {t:comparison(ref[t], maps[250-t])['1'] for t in ref}
            warnings = start_warnings(frames[250], fit)
            data.append(dict(draw=draw, frames=frames, warnings=warnings,
                             minimum=min(x['minimum'] for x in checks), peak=max(x['peak'] for x in checks)))
    (OUT/'priors.json').write_text(json.dumps(details, indent=2, allow_nan=False))
    summary = {}
    for name, runs in details.items():
        summary[name] = {}
        for mode in ('raw', 'marine'):
            by_draw = []
            for run in runs:
                errors = []
                for t in (245, 240):
                    f = run['frames'][t]
                    def profile(key):
                        x = f[key][mode]
                        return np.array([x['land_pct'], x['bands_pct_land'][0], x['median_m'],
                                         x['above_1km_pct_land'], x['enclosed']])
                    errors.append(np.r_[abs(profile('model')-profile('Earth')),
                                        f['land_errors'][mode]['disagreement_pct']])
                by_draw.append(np.mean(errors, axis=0))
            keys = ('land_pp', 'low_pp', 'median_m', 'high_pp', 'enclosed', 'disagreement_pct')
            summary[name][mode] = dict(mean=dict(zip(keys, np.mean(by_draw, axis=0), strict=True)),
                                       draws=[dict(zip(keys, d, strict=True)) for d in by_draw])
    (OUT/'errors.json').write_text(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == '__main__':
    with ProcessPoolExecutor(5) as pool:
        jobs = [pool.submit(prepare, pair) for pair in [('inherited','control'), ('both','exchange')]]
        runs = [pool.submit(branch, (n,d)) for d in (1,2) for n in NAMES[:2]]
        for job in jobs:
            job.result()
        runs += [pool.submit(branch, (n,d)) for d in range(3) for n in NAMES[2:]]
        for job in runs:
            job.result()
    evaluate()
