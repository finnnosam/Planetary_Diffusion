"""Reproduce the adopted 85 Ma branch, retaining inputs for frozen surface interventions."""
from pathlib import Path
import sys

import numpy as np
from planet_grid.fields import nearest_nodes
from planet_grid.paths import OUTPUTS
from scripts import earth_forced as forced, earth_windows as win
from scripts.historical_start import Driven

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p216-tracks'))
from reference import seeds
from measure import regions, grid
from collect import RUN, ROOT

OLD = OUTPUTS/'earth-carriers-222'/'85'
OUT = OUTPUTS/'earth-lowering-224'
NAMES = ['Australia', 'Amazon', 'Parana', 'Europe']


def points():
    cells, xyz = seeds()
    masks = regions(cells)
    ids = np.flatnonzero(np.logical_or.reduce([masks[n] for n in NAMES]))
    with np.load(OLD/'persist-paths.npz') as f:
        pos, key = f['pos'][:86, ids], f['key'][:86, ids]
    which = np.stack([masks[n][ids] for n in NAMES])
    return dict(site=ids+1, cells=cells[ids], xyz=xyz[ids], pos=pos, key=key,
                region=which.argmax(0), area=grid(180).area[cells[ids]]/1e6)


class Observe(Driven):
    def _rift(self):
        i = self.nodes
        w = self.world
        self.parts = dict(in_thick=w['thick'][i], in_sed=w['sed'][i], in_cont=w['cont'][i],
                          gap=self.new_crust[i], in_therm=w['therm'][i])
        reader = self.material_owner[i]*self.g.size+self._claim_idx[self.owner_slot[i],i]
        self.parts['reader'] = np.where(self.new_crust[i],-1,reader)
        delta = super()._rift()
        self.parts.update(rift=delta[i], post_rift=w['thick'][i])
        return delta

    def _funded_flow(self, before, rift, dt):
        th, unpaid = super()._funded_flow(before, rift, dt)
        i = self.nodes
        self.parts['flow'] = th[i]+unpaid[i]-before[i]-rift[i]
        return th, unpaid

    def _erode(self, thick):
        e, ds = super()._erode(thick)
        i = self.nodes
        self.parts.update(pre_erosion=thick[i], erosion=e[i], deposit=ds[i], early_z=self.z_last[i])
        return e, ds


def run():
    OUT.mkdir(exist_ok=True)
    data = points()
    sim, hosts = forced.resume(ROOT,85,RUN)
    sim.network_rule = forced.DEFAULT_NETWORK_RULE
    sim.__class__ = Observe
    g = sim.g
    np.savez_compressed(OUT/'points.npz',**data)
    for age in range(85,-1,-1):
        valid = data['key'][age]>=0
        pos = np.where(valid[:,None],data['pos'][age],data['xyz'])
        j = nearest_nodes(g,pos)
        sim.nodes = j
        sim.parts = {}
        if age < 85:
            wet = sim.z_last<0
            hosts,_ = forced.drive(sim,hosts,ROOT/'stages',age+1)
        win.water(sim)
        with np.load(OLD/f'persist/{age:03}.npz') as f:
            np.testing.assert_array_equal(win.keys(sim),f['live'].cumsum())
            np.testing.assert_array_equal([p.Q for p in sorted(sim.plates,key=lambda p:p.id)],f['Q'])
        z = sim._surface[1]
        if age<85 and age%5==0:
            with np.load(OLD/f'persist-audit/{age:03}.npz') as f:
                np.testing.assert_array_equal(z,f['z'])
        fields = {k:sim.world[k] for k in ('cont','thick','sed','therm','born')}
        air = sim.mantle.flow.h_air
        swell = sim.mantle.swells(sim.t)
        if age<85:
            p = sim.p
            np.testing.assert_allclose(sim.dyn,air*np.where(wet,p['rho_mantle']/(p['rho_mantle']-p['rho_water']),1.)+swell)
            sim.parts.update(wet=wet[j])
        np.savez_compressed(OUT/f'{age:03}.npz',**fields,**sim.parts, nodes=j, sea=sim.sea_level,
                            loading=sim.loading_sea_level, z=z, dyn=sim.dyn, air=air, swell=swell)
        if age%5==0:
            print('verified',age,sim.sea_level,flush=True)


if __name__ == '__main__':
    run()
