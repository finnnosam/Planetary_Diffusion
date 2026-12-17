"""Track the material feeding the largest early non-retirement transients."""
import json
import numpy as np
from verify231 import OUT, ROOT, initializer, forced, win, save


class Follow(win.Driven):
    def _rift(self):
        for age,i in self.targets.items():
            if -self.t != age:
                continue
            slot = self.owner_slot[i]
            ws,cs,wt = self._tent[slot]
            r = np.searchsorted(ws,i)
            assert ws[r] == i
            for j,f in zip(cs[r],wt[r]):
                if f > 0:
                    self.samples.append(dict(age=age,node=i,pid=self.plates[slot].id,j=j,
                                             weight=f,thick=self.plates[slot].thick[j]))
        return super()._rift()

    def _spread_collision(self, volume):
        spread = super()._spread_collision(volume)
        for p,j in self.watch:
            for slot,pl in enumerate(self.plates):
                if pl.id != p:
                    continue
                ix = np.flatnonzero((self.owner_slot==slot)&(self._claim_idx[slot]==j)&~self.new_crust)
                self.rows.append(dict(age=-self.t,pid=p,j=j,readers=len(ix),active=bool(pl.mask[j]),
                                      thick=pl.thick[j],raw=volume[ix].sum()/self.g.area[j],
                                      spread=spread[ix].sum()/self.g.area[j]))
        return spread


def run():
    log = OUT/'lagged/history.jsonl'
    h = {r['age']:r for r in map(json.loads,log.read_text().splitlines())}
    sim,meta = initializer(ROOT)
    forced.configure_motion(sim)
    sim.conserve_refills = False
    hosts = dict(zip(meta['initial_ids'],sim.plates,strict=True))
    short = forced.rotations(meta['initial_ids'])
    sim.__class__ = Follow
    sim.targets = {t:h[t]['before_erosion']['node'] for t in (236,227)}
    sim.samples,sim.rows = [],[]
    sim.watch = []
    for t,i in sim.targets.items():
        with np.load(OUT/f'lagged/{t:03}.npz') as f:
            sim.watch.append(divmod(int(f['reader'].cumsum()[i]),sim.g.size))
    for t in range(249,min(sim.targets)-1,-1):
        hosts,_ = win.advance(sim,hosts,short,t+1,ROOT)
        assert win.digest(sim.state()) == h[t]['digest']
    save(OUT/'contributors.csv',sim.samples)
    save(OUT/'columns.csv',sim.rows)


if __name__ == '__main__':
    run()
