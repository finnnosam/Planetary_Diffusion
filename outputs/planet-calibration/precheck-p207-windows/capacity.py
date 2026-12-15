"""Exact common-water comparison by ocean age and capacity on rotating material."""
import argparse
import copy
import numpy as np

from planet_grid.fields import nearest_nodes
from planet_tectonics.isostasy import ocean_depth
from scripts.earth_event_atlas import save
from scripts.earth_window_read import Regions,Steps,instrument
from scripts.earth_window_floor import local_metrics
from scripts.earth_windows import OUT,control


class Gaps(Steps):
    def step(self):
        self.start_Q = np.stack([p.Q for p in self.plates])
        _,claims = self._claims()
        self.after_assignment = ~claims.any(0)
        del claims
        super().step()

    def _world_from(self,*args,**kwargs):
        super()._world_from(*args,**kwargs)
        # Undo the assigned plate's rotation for the whole assemblage.
        # This is a no-*relative*-motion control on the same rotated samples.
        j = np.flatnonzero(self.new_crust)
        slot = self.owner_slot[j]
        xyz = self.g.xyz[j].copy()
        for k,pl in enumerate(self.plates):
            q = slot==k
            xyz[q] = (xyz[q]@pl.Q)@self.start_Q[k].T
        free = np.ones(len(j),bool)
        for k,pl in enumerate(self.plates):
            idx = nearest_nodes(self.g,xyz@self.start_Q[k])
            free &= ~pl.mask[idx]
        self.rigid = np.zeros(self.g.size,bool)
        self.rigid[j] = free
        # Record whether the rotation ever fills these gaps on a
        # receiving grid. Some world gap cells have no plate preimage.
        self.openings = np.zeros(self.g.size,float)
        for k,pl in enumerate(self.plates):
            w = self._forward_nodes(pl)
            new = ~pl.mask & self.new_crust[w] & (self.owner_slot[w]==k)
            np.add.at(self.openings,w[new],self.g.area[new]/1.e12)


def terms(s):
    z = s._surface[1]
    bed = z+s.sea_level
    w = s.world
    o = ~w['cont']
    a = s.g.area/1.e12
    age = np.where(o,s.t-w['born'],0.)
    depth = ocean_depth(age,s.p)
    excess = w['thick']-s.p['ocean_thick_m']
    flex = bed+depth-excess-s._surface[2]-s.dyn
    assert not s._continuous_mantle()
    fields = dict(age=depth,crust=-excess,cover=-s._surface[2],flex=-flex,mantle=-s.dyn)
    ocean = a[o].sum()
    sums = {k:(v[o]@a[o])/ocean for k,v in fields.items()}
    np.testing.assert_allclose(sum(sums.values()),-np.average(bed[o],weights=a[o]),atol=1.e-7)
    return dict(time=int(-s.t),bed=bed,ocean=o,sea=s.sea_level,age=age,terms=sums)


def compare(g,before,after):
    a = g.area/1.e12
    s0,s1 = before['sea'],after['sea']
    ds = s1-s0
    level = .5*(s0+s1)
    def extract(state):
        o = state['ocean']
        z = state['bed']-level
        capacity = np.maximum(-z,0.)
        sea = state['sea']
        change = abs(np.maximum(sea-state['bed'],0.)-capacity)
        mass = a[o].sum()
        terms = dict(state['terms'],land=a[o]@np.maximum(z[o],0.)/mass)
        depth = a[o]@capacity[o]/mass
        np.testing.assert_allclose(sum(terms.values())+level,depth,atol=1.e-7)
        return a@change,a[~o]@capacity[~o],mass,terms,depth
    x,c0,a0,u,d0 = extract(before)
    y,c1,a1,v,d1 = extract(after)
    assert abs(ds)>1.e-9
    wet = (x+y)/abs(ds)
    share = .5*(a0+a1)/wet
    parts = dict(continental=(c0-c1)/wet,ocean_area=.5*(a0-a1)*(d0+d1)/wet,
                 **{k:share*(u[k]-v[k]) for k in u})
    np.testing.assert_allclose(sum(parts.values()),ds,atol=.0001)
    return dict(start=before['time'],end=after['time'],delta=ds,wet=wet,**parts)


def rank_read(s,r,old,new):
    """Keep the age distribution of the earlier ocean. Treat ties at their common midpoint."""
    g = s.g
    a = g.area
    def order(v):
        use = np.flatnonzero(v['ocean'])
        ix = use[np.argsort(v['age'][use],kind='stable')]
        return ix,(np.cumsum(a[ix])-.5*a[ix])/a[ix].sum()
    i0,q0 = order(old)
    i1,_ = order(new)
    unique,idx = np.unique(new['age'][i1],return_inverse=True)
    mass = np.bincount(idx,weights=a[i1])
    q = (np.cumsum(mass)-.5*mass)/mass.sum()
    ideal = np.interp(q,q0,old['age'][i0])[idx]
    f = copy.copy(s)
    f.world = dict(s.world,born=s.world['born'].copy())
    f.sea_level = s.loading_sea_level
    z,_,sea = f.surface()
    np.testing.assert_array_equal(z,s._surface[1])
    for mode in ('actual','prior_age'):
        if mode=='prior_age':
            f.world['born'][i1] = s.t-ideal
            z,_,sea = f.surface()
        np.testing.assert_allclose(a@np.maximum(-z,0.)/1e9,s.p['water_volume_km3'],rtol=1.e-7)
        age = f.t-f.world['born'][i1]
        depth = np.average(ocean_depth(age,f.p),weights=a[i1])
        for name,_,row in local_metrics(r,new['time'],z[r.paths['world'][new['time']]]):
            yield dict(start=old['time'],age=new['time'],mode=mode,sea=sea,depth=depth,region=name,**row)


def run(start,end):
    diag,steps,reads = [],[],[]
    previous = first = r = None
    def obs(s,h,st):
        nonlocal previous,first,r
        now = terms(s)
        t = now['time']
        a = s.g.area/1.e12
        if previous is None:
            first = now
            r = Regions(s.g)
        else:
            steps.append(compare(s.g,previous,now))
            o = now['ocean']
            b = s.new_crust&o
            age = now['age']
            gap = s.after_assignment
            openings = s.openings
            diag.append(dict(age=t,sea=s.sea_level,area=a[o].sum(),mean=np.average(age[o],weights=a[o]),
                             depth=now['terms']['age'],young=a[o&(age<10)].sum(),old=a[o&(age>100)].sum(),
                             new=a[b].sum(),birth= open_volume(openings,b),none=a[b&(openings==0)].sum(),
                             assign=a[gap].sum(),prior=a[b&gap].sum(),rigid=a[b&s.rigid].sum(),
                             actual_rigid=open_volume(openings,b&s.rigid),separation=open_volume(openings,b&~s.rigid),
                             land_born=a[s.new_crust&~o].sum()))
            if t in (125,120,115,114,110,100,90,30,20,10,0,end):
                reads.extend(rank_read(s,r,first,now))
            if t in (125,114,0,end):
                print('capacity',compare(s.g,first,now),flush=True)
        previous = now
        instrument(s,Gaps)
    control(start,end,obs)
    for name,rows in [('age',diag),('budget',steps),('solve',reads)]:
        save(OUT/f'capacity-{start}-{name}.csv',rows)


def open_volume(openings,q):
    return openings[q].sum()


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('start',type=int)
    p.add_argument('end',type=int)
    a = p.parse_args()
    run(a.start,a.end)
