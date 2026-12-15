"""Prescribed ocean capacity by exposed, buried and newly sampled columns.
Each depth sum is in m Mkm². No assumed ocean age enters the normal trajectory.
"""
import argparse
import copy

import numpy as np
from planet_grid.fields import nearest_nodes
from planet_tectonics.isostasy import ocean_depth
from scripts.earth_event_atlas import save
from scripts.earth_window_branch import simulate
from scripts.earth_window_floor import Depth, local_metrics
from scripts.earth_windows import reference
from capacity import Gaps


def stock(s, phase, *, future=False):
    """Ocean material volume, cooling depth, and the rolling 10 Myr cohort."""
    rows = []
    t = s.t + (s.p['dt_myr'] if future else 0.)
    for j,label in enumerate(('exposed','under','world')):
        q = np.zeros(7)
        sources = [s.world] if label=='world' else s.plates
        for pl in sources:
            if isinstance(pl,dict):
                mask = ~pl['cont']
                data = pl
            else:
                mask = pl.mask & ~pl.cont & ((pl.under>0)==bool(j))
                data = vars(pl)
            if not mask.any():
                continue
            a = s.g.area[mask]/1.e12
            age = t-data['born'][mask].astype(float)
            depth = ocean_depth(age,s.p)
            q += [a.sum(),a@depth,a@data['thick'][mask],a@data['sed'][mask],a[age<10].sum(),a[age>100].sum(),a[age==0].sum()]
        rows.append(dict(age=int(-t),phase=phase,store=label,area=q[0],m_area=q[1],crust=q[2],sed=q[3],young=q[4],old=q[5],born=q[6]))
    return rows


class Trace(Gaps):
    def step(self):
        self.cohorts.extend(stock(self,'assigned'))
        self.cohorts.extend(stock(self,'cooled',future=True))
        self.older = self.world
        super().step()
        del self.older
        self.cohorts.extend(stock(self,'committed'))

    def _rift(self):
        v = super()._rift()
        t = int(-self.t)
        w = self.world
        j = np.flatnonzero(self.new_crust&~w['cont'])
        u = self.g.xyz[j].copy()
        for k,pl in enumerate(self.plates):
            m = self.owner_slot[j]==k
            u[m] = (u[m]@pl.Q)@self.start_Q[k].T
        i = nearest_nodes(self.g,u)
        prior = self.older['born'][i]
        ocean = ~self.older['cont'][i]
        age = self.t-prior
        rigid = self.rigid[j]
        active = self.openings[j] > 0
        a = self.g.area[j]/1.e12
        self.proxy = {}
        for mode,use in [('rigid',rigid),('all',np.ones_like(rigid))]:
            mask = use&ocean
            self.proxy[mode] = (j[mask],prior[mask])
            for label,sel in [('total',use),('land',use&~ocean),('ocean',mask),
                              ('repeat',mask&(age<=1)),('mature',mask&(age>10)),
                              ('previous_gap',mask&self.after_assignment[i])]:
                self.tally.append(dict(age=t,set=mode,source=label,area=a[sel].sum(),
                    receivers=a[sel&active].sum(),paid=self.openings[j[sel]].sum(),
                    age_area=a[sel]@np.where(ocean,age,0.)[sel],
                    depth=a[sel]@(ocean_depth(np.where(ocean,age,0.)[sel],self.p)-ocean_depth(np.array([0.]),self.p))))
        if self.mode!='control':
            idx,epoch = self.proxy[self.mode]
            w['born'][idx] = epoch
        return v


def run(start,end,mode):
    depth = Depth(end)
    def init(s,h,out):
        s.cohorts = stock(s,'committed')
        s.tally = []
        s.mode = mode
        s.trial = []

    def report(s,h,st,result,out):
        depth(s,h,st,result,out)
        if mode=='control' and s.t>-start:
            for case,(idx,epoch) in s.proxy.items():
                f = copy.copy(s)
                f.world = dict(s.world,born=s.world['born'].copy())
                f.sea_level = s.loading_sea_level
                eligible = ~s.world['cont'][idx]
                f.world['born'][idx[eligible]] = epoch[eligible]
                z,_,sea = f.surface()
                np.testing.assert_allclose(f.g.area@np.maximum(-z,0.)/1e9,s.p['water_volume_km3'],rtol=1.e-7)
                t = int(-s.t)
                for name,_,row in local_metrics(depth.reg,t,z[depth.reg.paths['world'][t]]):
                    s.trial.append(dict(age=t,region=name,case=case,sea=sea,actual=s.sea_level,**row))
        if s.t==-end:
            save(out/'stock.csv',s.cohorts)
            save(out/'origin.csv',s.tally)
            if s.trial:
                save(out/'trial.csv',s.trial)
    simulate(f'cohorts-{start}-{mode}',start,end,initialise=init,after=report,observer=Trace,
             gates=False,keep=(125,114,20,10),expect=reference() if mode=='control' else None)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('start',type=int)
    p.add_argument('end',type=int)
    p.add_argument('modes',nargs='+',choices=['control','rigid','all'])
    a = p.parse_args()
    for mode in a.modes:
        run(a.start,a.end,mode)
