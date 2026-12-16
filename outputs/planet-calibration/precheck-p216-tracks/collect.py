"""Replay pass 215 unchanged. Cache column addresses, not a second set of restarts."""
import json
import sys

import numpy as np

from planet_grid.fields import nearest_nodes
from planet_grid.paths import OUTPUTS
from scripts import earth_forced as forced, earth_windows as win
from scripts.historical_start import Driven

ROOT = OUTPUTS/'earth-response-211'/'physical'
RUN = 'material-215-full'
OUT = OUTPUTS/'earth-tracks-216'
CACHE = OUT/'cache'


def diff(a):
    return np.diff(a.astype('i4'), prepend=np.int32(0))


class Trace(Driven):
    def _on_host_move(self, src, old, dst, new):
        self.moves.append(np.stack([src.id*self.g.size+old, dst.id*self.g.size+new]))

    def _merge_shares(self, small, k, j, free, big):
        self.weld.append(big.id*self.g.size+k)
        return super()._merge_shares(small, k, j, free, big)

    def _carry_columns(self, small, P, js):
        self.weld.append(P.id*self.g.size+nearest_nodes(self.g, (self.g.xyz[js]@small.Q.T)@P.Q))
        return super()._carry_columns(small, P, js)

    def merge(self, big, small):
        old = big.mask.copy()
        super().merge(big, small)
        self.weld.append(big.id*self.g.size+np.flatnonzero(big.mask & ~old))

    def step(self):
        self.entered = win.keys(self)
        self.before = {p.id:p.Q.copy() for p in self.plates}
        super().step()

    def _rift(self):
        i = self._claim_idx[self.owner_slot, np.arange(self.g.size)]
        mat = getattr(self, 'material_owner', self.owner)
        self.reader = np.where(self.new_crust, -1, mat*self.g.size+i)
        return super()._rift()


def collect(start, end):
    CACHE.mkdir(exist_ok=True, parents=True)
    hashes = {d['age']:d['hash'] for d in json.loads((ROOT/RUN/'response.json').read_text())}
    if start == 250:
        sim, hosts, short = win.start(ROOT)
        sim.advect_domains = True
        sim.parent_frame = 'retain'
        sim.crossing_rule = 'material'
    else:
        sim, hosts = forced.resume(ROOT, start, RUN)
        short = None
    sim.__class__ = Trace
    for age in range(start, end-1, -1):
        sim.moves, sim.weld = [], []
        if age != start:
            hosts, _ = win.advance(sim, hosts, short, age+1, ROOT)
        state = sim.state()
        if win.digest(state) != hashes[age]:
            raise ValueError(f'{age} Ma hash mismatch')
        win.water(sim)
        if age == start and start != 250:
            continue
        plates = sorted(sim.plates, key=lambda p:p.id)
        ids = {p.id:k for k,p in hosts.items()}
        ids.update(getattr(sim, 'remnants', {}))
        live = win.keys(sim)
        extra = {}
        if age < 250:
            extra.update(entered=diff(sim.entered), reader=diff(sim.reader),
                         before=[sim.before[p.id] for p in plates],
                         moves=np.concatenate(sim.moves+[np.empty((2,0))], axis=1).astype('i4'),
                         weld=np.concatenate(sim.weld+[np.empty(0)]).astype('i4'))
        if age % 5 == 0:
            extra.update(z=state['elevation_m'], cont=np.packbits(state['continental']))
        np.savez_compressed(CACHE/f'{age:03}.npz', digest=hashes[age], live=diff(live),
                            buried=np.packbits(np.concatenate([p.under[p.mask]>0 for p in plates])),
                            ids=[p.id for p in plates], host=[ids[p.id] for p in plates],
                            Q=[p.Q for p in plates], sea=state['sea_level_m'], **extra)
        if age % 5 == 0:
            print(age, 'verified', flush=True)


if __name__ == '__main__':
    for a,b in zip(sys.argv[1::2], sys.argv[2::2], strict=True):
        collect(int(a), int(b))
