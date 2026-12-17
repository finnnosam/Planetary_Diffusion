"""Follow the original spike locations through handover and compare the whole Earth's maximum."""
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p230-sinking'))
from restart230 import restore, forced, ROOT, win, OUT as SOURCE
from verify228 import resume, history
from scripts.earth_event_atlas import save
from planet_grid.paths import OUTPUTS

OUT = OUTPUTS/'earth-handover-231'


class Observe(win.Driven):
    def observe(self, pl, event):
        if pl.id == self.watch:
            j = self.local
            self.log.append(dict(age=self.age, event=event, plate=pl.id, local=j,
                                 live=bool(pl.mask[j]), thick=float(pl.thick[j]), sed=float(pl.sed[j])))

    def merge(self, big, small):
        self.observe(big, f'before weld {small.id}')
        super().merge(big, small)
        self.observe(big, f'after weld {small.id}')

    def _carry_columns(self, small, P, js):
        self.observe(P, f'before carry {small.id}')
        gained = super()._carry_columns(small, P, js)
        self.observe(P, f'after carry {small.id}')
        return gained

    def _merge_shares(self, small, k, j, free, big):
        sh, take = super()._merge_shares(small, k, j, free, big)
        if big.id == self.watch and self.local in k:
            i = j[k == self.local].item()
            self.observe(big, f'input {small.id}/{i} {small.thick[i]} shared {sh["thick"][i]}')
        return sh, take


def run(arm, mode):
    lag = arm == 'lagged'
    sim, hosts = restore('partial',85) if lag else resume(arm,85)
    old = list(map(json.loads,(SOURCE/'lagged/history.jsonl').read_text().splitlines())) if lag else history(arm)
    end = 78 if lag else 82
    sim.__class__ = Observe
    sim.log = []
    if mode == 'separate':
        sim.separate_grids = True
    elif mode == 'retain':
        sim.retain_continents = True
    else:
        assert mode == 'control'
    rows = []
    for t in range(84,end-1,-1):
        node = old[250-t]['before_erosion']['node']
        sim.age = t
        with np.load((SOURCE if lag else OUTPUTS/'earth-history-228')/arm/f'{t:03}.npz') as frame:
            sim.watch, sim.local = divmod(int(frame['reader'].cumsum()[node]),sim.g.size)
        for p in sim.plates:
            sim.observe(p,'start')
        hosts, info = forced.drive(sim,hosts,ROOT/'stages',t+1)
        win.water(sim)
        st = sim.state()
        if mode == 'control':
            assert win.digest(st) == old[250-t]['digest']
        peak = forced.erosion_peak(sim,st)['before_erosion']
        row = dict(age=t,peak=peak['peak_m'],node=peak['node'],prior_node=node,
                   height=sim.z_last[node],committed=sim._surface[1].max(),
                   crust=info['crust_delta_km3'],sediment=info['sediment_delta_km3'])
        rows.append(row)
        print(arm,mode,row,flush=True)
    OUT.mkdir(exist_ok=True)
    save(OUT/f'{arm}-{mode}.csv',rows)
    if sim.log:
        save(OUT/f'{arm}-{mode}-log.csv',sim.log)


if __name__ == '__main__':
    for arm in ('lagged','continuous'):
        run(arm,sys.argv[1])
