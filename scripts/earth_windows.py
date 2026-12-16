"""Verified short replays of the pass 206 prescribed Earth.

Run python -m scripts.earth_windows build once with NUMBA_NUM_THREADS=2.
The cache is outside the public plate contract. No full private rasters.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from planet_grid.paths import OUTPUTS
from scripts import earth_forced as forced
from scripts.earth_drift import AGES
from scripts.historical_start import Driven
from scripts.plate_origins import FIELDS

ROOT = OUTPUTS/'earth-start-206-arc'
OUT = OUTPUTS/'earth-windows-207'
CACHE = OUT/'cache'
DEPARTURES = (240, 225, 210, 200, 180, 165, 150, 130, 115, 90, 70, 51, 45, 40, 35, 30, 25, 20, 15, 10, 5, 1)


def digest(state):
    h = hashlib.sha256()
    for key, x in sorted(state.items()):
        h.update(key.encode())
        a = np.asarray(x)
        h.update(str((a.dtype, a.shape)).encode())
        h.update(np.ascontiguousarray(a).view(np.uint8))
    return h.hexdigest()


def water(sim):
    value = float(np.maximum(-sim._surface[1], 0.)@sim.g.area/1e9)
    np.testing.assert_allclose(value, sim.p['water_volume_km3'], rtol=1.e-7)
    return value


def start(root=ROOT):
    sim, meta = forced._restore_driver(root)
    sim.network_rule = 'nearest'  # Rebuild the archived pass 206 history.
    hosts = dict(zip(meta['initial_ids'], sim.plates, strict=True))
    sim.complete_host_search = True
    return sim, hosts, forced.rotations(meta['initial_ids'])


def advance(sim, hosts, short, departure, root=ROOT):
    if departure <= 240:
        return forced.drive(sim, hosts, root/'stages', departure)
    expected = forced.prescribe(sim, short[250-departure])
    sim.step()
    np.testing.assert_allclose([p.Q for p in sim.plates], expected, rtol=0., atol=1.e-8)
    return hosts, {}


def check_frame(root, state, row, sim, info):
    t = int(-sim.t)
    result = dict(**forced.monitor(sim, state), sea=float(state['sea_level_m']), **info)
    if t != 250:
        result.update(forced.erosion_peak(sim, state))
    for k, x in result.items():
        if x != row[k]:
            raise ValueError(f'{t} Ma: {k} {x} differs from {row[k]}')
    if t in AGES:
        with np.load(root/f'forced/{t:03}.npz') as original:
            for k in FIELDS:
                np.testing.assert_array_equal(original[k], state[k], err_msg=f'{t} Ma {k}')


def keys(sim):
    return np.concatenate([np.flatnonzero(p.mask).astype(np.int32)+p.id*sim.g.size
                           for p in sorted(sim.plates, key=lambda p: p.id)])


class Addresses(Driven):
    """Observe host moves and pre-rotation membership without altering the step."""

    def _on_host_move(self, src, old, dst, new):
        n = self.g.size
        self.moves.append(np.stack((src.id*n+old, dst.id*n+new)))

    def step(self):
        self.entered = keys(self)
        super().step()

    def _rift(self):
        if self.t == 0:
            i = self._claim_idx[self.owner_slot, np.arange(self.g.size)]
            self.reader = np.where(self.new_crust, -1, self.owner*self.g.size+i).astype('i4')
        return super()._rift()


def build():
    CACHE.mkdir(parents=True, exist_ok=False)
    rows = [json.loads(x) for x in (ROOT/'forced/history.jsonl').read_text().splitlines()]
    sim, hosts, short = start()
    checks = {}
    for age in range(250, -1, -1):
        extra = {}
        info = {}
        if age < 250:
            sim.__class__ = Addresses
            sim.moves = []
            hosts, info = advance(sim, hosts, short, age+1)
            sim.__class__ = Driven
            moves = vars(sim).pop('moves')
            extra['moves'] = np.concatenate(moves+[np.empty((2, 0), dtype='i4')], axis=1).astype('i4')
            extra['entered'] = np.diff(vars(sim).pop('entered'), prepend=np.int32(0))
            if not age:
                extra['reader'] = vars(sim).pop('reader')
        st = sim.state()
        check_frame(ROOT, st, rows[250-age], sim, info)
        water(sim)
        checks[age] = digest(st)
        live = keys(sim)
        ids = {p.id: k for k, p in hosts.items()}
        plates = sorted(sim.plates, key=lambda p: p.id)
        buried = np.concatenate([np.flatnonzero(p.mask & (p.under > 0))+p.id*sim.g.size for p in plates])
        with (CACHE/f'address-{age:03}.npz').open('xb') as f:
            np.savez_compressed(f, ids=[p.id for p in plates], host=[ids[p.id] for p in plates],
                                Q=np.stack([p.Q for p in plates]), live=np.diff(live, prepend=np.int32(0)),
                                buried=buried.astype('i4'), **extra)
        if age in DEPARTURES:
            forced.save_checkpoint(ROOT, CACHE, sim, hosts)
        if age % 5 == 0 or age in DEPARTURES:
            print(age, 'Ma verified', len(live), 'material cells', flush=True)
    (CACHE/'verified.json').write_text(json.dumps(dict(identity=forced._identity(ROOT), states=checks)))


def reference():
    data = json.loads((CACHE/'verified.json').read_text())
    if data['identity'] != forced._identity(ROOT) or len(data['states']) != 251:
        raise ValueError('Different initial history or incomplete control')
    return data['states']


def control(age, until, observe=None):
    checks = reference()

    def read(sim, hosts, st):
        t = int(-sim.t)
        if digest(st) != checks[str(t)]:
            raise ValueError(f'Different full state at {t} Ma')
        water(sim)
        if observe is not None:
            observe(sim, hosts, st)

    forced.verify(ROOT, 'forced', age, until, restart_folder=CACHE, observe=read)


def extra(age):
    """Rebuild one closer departure from a previous verified save."""
    forced.checkpoint_ages([age])
    target = CACHE/f'restart-{age:03}.npz'
    if not target.exists():
        older = min(t for t in DEPARTURES if t>age)

        def capture(sim, hosts, state):
            if sim.t==-age:
                forced.save_checkpoint(ROOT,CACHE,sim,hosts)

        control(older,age,capture)
    control(age,age-1)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['build', 'verify', 'extra'])
    parser.add_argument('--age', type=int, default=40)
    parser.add_argument('--until', type=int, default=0)
    args = parser.parse_args()
    if args.action == 'build':
        build()
    elif args.action == 'extra':
        extra(args.age)
    else:
        control(args.age, args.until)
