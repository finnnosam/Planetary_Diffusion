"""Per-Myr observations of the conserved prescribed replay. No changes to the plate output contract."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json

import numpy as np

from planet_grid.paths import OUTPUTS
from planet_tectonics.lithosphere import elevation_term, submerged_increment
from scripts import earth_forced as forced
from scripts.historical_start import Driven
from scripts.plate_origins import FIELDS

ROOT = OUTPUTS/'earth-motion-198-conserved'
OUT = OUTPUTS/'earth-events-205a'
SEGMENTS = [(240, 130), (130, 85), (85, 51), (51, 10), (10, 1), (1, 0)]


def material(sim, prefix):
    """Sparse plate-frame addresses. Keep hidden cells, independently of what the world reads."""
    rows = []
    for p in sim.plates:
        i = np.flatnonzero(p.mask)
        rows.append((i+p.id*sim.g.size, p.thick[i], p.sed[i], p.cont[i], p.under[i]))
    return {prefix+k: np.concatenate(v).astype(dtype)
            for (k, dtype), v in zip(dict(key='i4', crust='f4', sed='f4', cont='?', under='i2').items(),
                                     zip(*rows), strict=True)}


class Traced(Driven):
    """Hooks only on this diagnostic instance. Detach before writing a restart."""

    def _on_host_move(self, src, old, dst, new):
        n = self.g.size
        self.moves.append(np.stack((src.id*n+old, dst.id*n+new)))

    def step(self):
        self.record.update(material(self, 'in_'))
        super().step()

    def _rift(self):
        w = self.world
        self.record.update(gather=w['thick'].copy(), incoming=w['sed'].copy(),
                           reader=self._claim_idx[self.owner_slot, np.arange(self.g.size)].astype('i4'))
        rift = super()._rift()
        self.record['rift'] = rift.copy()
        return rift

    def _erode(self, thick):
        self.record['deformed'] = thick.copy()
        cut, deposit = super()._erode(thick)
        self.record.update(cut=cut, deposit=deposit, before=self.z_last, before_sea=self.sea_level)
        return cut, deposit

    def _funded_flow(self, before, rift, dt):
        th, unpaid = super()._funded_flow(before, rift, dt)
        self.record['flow'] = th+unpaid-before-rift
        return th, unpaid


def observe(sim, hosts, state, folder, checkpoint=False):
    age = int(-sim.t)
    if isinstance(sim, Traced):
        rec = vars(sim).pop('record')
        rec['moves'] = np.concatenate(vars(sim).pop('moves') + [np.empty((2, 0), dtype='i4')], axis=1).astype('i4')
        sim.__class__ = Driven
    else:
        rec = {}
    if checkpoint:
        forced.save_checkpoint(ROOT, folder, sim, hosts)
    rec.update(material(sim, 'out_'))
    keys = {p.id: k for k, p in hosts.items()}
    keys.update(getattr(sim, 'remnants', {}))
    rec.update(ids=np.array([p.id for p in sim.plates]), host=np.array([keys[p.id] for p in sim.plates]),
               Q=np.stack([p.Q for p in sim.plates]), load=sim.loading_sea_level)
    for k in (*FIELDS, 'sea_level_m', 'dynamic_topography_m', 'dynamic_topography_air_m', 'sediment_m',
              'sediment_bulk_m', 'lithosphere_age_myr', 'tectonic_thickening_m', 'new_crust',
              'convergence_mm_yr', 'boundary_type'):
        rec[k] = state[k]
    # Invert the last thermal increment on the lagged, below-water branch.
    p = sim.p
    if (p['thermal_water_rule'], p['mantle_water_rule']) != ('below', 'lagged'):
        raise ValueError('Different loading convention')
    dl = np.where(sim.world['cont'], elevation_term(sim.t-sim.world['therm'], p), 0.)
    rec['thermal'] = -submerged_increment(sim._surface[1]+sim.sea_level-sim.loading_sea_level, -dl, p)
    with (folder/f'{age:03}.npz').open('xb') as f:
        np.savez(f, **{k: v.astype('f4') if isinstance(v, np.ndarray) and v.dtype == np.float64 and k != 'Q' else v
                       for k, v in rec.items()})
    print(folder.name, age, flush=True)
    sim.__class__ = Traced
    sim.record, sim.moves = {}, []


def prefix(folder):
    sim, meta = forced._restore_driver(ROOT)
    hosts = dict(zip(meta['initial_ids'], sim.plates, strict=True))
    stages = forced.rotations(meta['initial_ids'])
    log = (ROOT/'forced/history.jsonl').read_text().splitlines()
    for step in range(11):
        t = 250-step
        if step:
            expected = forced.prescribe(sim, stages[step-1])
            sim.step()
            np.testing.assert_allclose([p.Q for p in sim.plates], expected, rtol=0, atol=1.e-8)
        state = sim.state()
        row = dict(**forced.monitor(sim, state), sea=float(state['sea_level_m']))
        if step:
            row.update(forced.erosion_peak(sim, state))
        saved = json.loads(log[step])
        if any(saved[k] != v for k, v in row.items()):
            raise ValueError(f'Different prefix at {t}')
        if t in (250, 240):
            with np.load(ROOT/f'forced/{t:03}.npz') as data:
                for k in FIELDS:
                    np.testing.assert_array_equal(state[k], data[k])
        observe(sim, hosts, state, folder)


def control(start, end):
    folder = OUT/str(start)
    folder.mkdir(parents=True, exist_ok=False)

    def snapshot(sim, hosts, state):
        t = int(-sim.t)
        observe(sim, hosts, state, folder, t < start and t > end and t % 10 == 0)

    if start == 250:
        prefix(folder)
    else:
        forced.verify(ROOT, 'forced', start, end, observe=snapshot)
    (folder/'verified.json').write_text(json.dumps([start, end, forced._identity(ROOT)]))


def flow_replay():
    """Recover flow separately when reusing the first captures, made before that hook."""
    folder = OUT/'flow'
    folder.mkdir(exist_ok=False)

    def read(sim, hosts, state):
        if isinstance(sim, Traced):
            t = int(-sim.t)
            np.save(folder/f'{t:03}', sim.record['flow'].astype('f4'))
            print('flow', t, flush=True)
        sim.__class__ = Traced
        sim.record, sim.moves = {}, []

    for a, b in [(85, 51), (51, 10), (10, 0)]:
        forced.verify(ROOT, 'forced', a, b, observe=read)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--start', nargs='+', type=int, default=[250]+[a for a, b in SEGMENTS])
    parser.add_argument('--flow-only', action='store_true')
    args = parser.parse_args()
    if args.flow_only:
        flow_replay()
        raise SystemExit
    with ProcessPoolExecutor(4) as pool:
        jobs = [pool.submit(control, a, b) for a, b in SEGMENTS+[(250, 240)] if a in args.start]
        for job in jobs:
            if job.exception():
                print(job.exception())
        for job in jobs:
            job.result()
