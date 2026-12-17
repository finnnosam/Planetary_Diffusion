"""Verify fresh launcher physics and restart continuity, and locate remaining transient peaks."""
import json
import sys
from unittest.mock import patch

import numpy as np

from probe231 import forced, win, ROOT, OUT, save
from run231 import ADOPTED
from scripts.earth_motion import motion_parameters
from scripts.historical_start import historical
from scripts.earth_relief import restore


def initializer(root):
    # Rebuild directly with the new launcher's defaults on the shared 250 Ma inversion.
    changes = motion_parameters(None)
    sim, meta = historical(root/'initial.npz', 0, changes, sim_class=win.Driven)
    restore(root, sim)
    meta.update(changes=changes, params_effective=json.loads(json.dumps(sim.p)))
    assert meta['params_effective'] == json.loads((OUT/'lagged/params.json').read_text())
    return sim, meta


class Observe(win.Driven):
    def _on_host_move(self, src, old, dst, new):
        if dst.id == self.pid and self.local in new:
            j = old[new == self.local].item()
            self.info.update(donor=src.id, prior=float(src.thick[j]),
                             ratio=self.g.area[j]/self.g.area[self.local])

    def _rift(self):
        i = self.node
        assert getattr(self,'material_owner',self.owner)[i] == self.pid or self.pid == -1
        self.info.update(entry=float(self.world['thick'][i]), sed=float(self.world['sed'][i]),
                         mantle=float(self.dyn[i]), gap=bool(self.new_crust[i]))
        return super()._rift()

    def _subduction_thickening(self, th):
        sub = super()._subduction_thickening(th)
        self.info.update(after_flow=float(th[self.node]), sub=float(sub[self.node]))
        return sub

    def _erode(self, th):
        i = self.node
        self.info.update(pre_thick=float(th[i]))
        result = super()._erode(th)
        self.info.update(peak=float(self.z_last[i]), erosion=float(result[0][i]))
        return result


def verify(age, stop, directory=ADOPTED):
    base = directory/'lagged'
    expected = {r['age']: r for r in map(json.loads,(base/'history.jsonl').read_text().splitlines())}
    with patch.object(forced,'_restore_driver', initializer):
        if age == 250:
            sim,hosts,short = win.start(ROOT)
            sim.network_rule = forced.DEFAULT_NETWORK_RULE
            forced.configure_motion(sim)
            if directory == OUT:
                sim.conserve_refills = False
        else:
            sim,hosts = forced.resume(ROOT,age,base)
            short = None
    assert sim.retain_continents and sim.advect_domains and sim.crossing_rule == 'material'
    assert getattr(sim, 'conserve_refills', False) == (directory == ADOPTED)
    sim.__class__ = Observe
    rows = []
    for t in range(age,stop-1,-1):
        if t < age:
            sim.node = expected[t]['before_erosion']['node']
            with np.load(base/f'{t:03}.npz') as frame:
                sim.pid,sim.local = divmod(int(frame['reader'].cumsum()[sim.node]),sim.g.size)
            sim.info = dict(age=t,node=sim.node,pid=sim.pid,local=sim.local,donor=None,prior=None,ratio=None)
            hosts,stats = win.advance(sim,hosts,short,t+1,ROOT)
            if t < 240:
                assert stats['retain_continents']
            sim.info.update(committed=sim._surface[1][sim.node])
            rows.append(sim.info)
            if sim.info['peak'] > 25000:
                print(sim.info,flush=True)
        win.water(sim)
        assert win.digest(sim.state()) == expected[t]['digest'],t
        with np.load(base/f'{t:03}.npz') as frame:
            np.testing.assert_array_equal(frame['live'].cumsum(),win.keys(sim))
    save(directory/f'replay-{age}.csv',rows)
    print('Verified',age,stop,flush=True)


if __name__ == '__main__':
    verify(*map(int,sys.argv[1:3]), directory=OUT if 'retire' in sys.argv else ADOPTED)
