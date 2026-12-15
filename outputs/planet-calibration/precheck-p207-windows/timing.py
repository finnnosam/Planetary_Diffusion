"""Do the roots and collisional crust reach the same column on the same step?"""
import argparse
import hashlib
from unittest.mock import patch

import numpy as np

from planet_tectonics import composition as comp
from planet_tectonics.lithosphere import thickness_km, frame
from scripts.earth_window_branch import simulate,departure
from scripts.earth_window_read import Steps,Regions,instrument
from scripts.earth_window_floor import Depth,local_metrics
from scripts.earth_windows import OUT,ROOT,forced,reference,digest,water
from scripts.earth_event_atlas import save

ORIGINAL = comp._collision_roots


class Phase(Steps):
    def _update_rasters(self, *args, **kwargs):
        original = self.world['therm'].copy()
        super()._update_rasters(*args,**kwargs)
        reset = self._thermal_resets(self.collided)
        self.last = self.world['therm']
        self.prior = np.where(reset,self.t,original)
        if self.mode=='material':
            np.testing.assert_array_equal(self.prior,self.world['therm'])

    def commit_surface(self):
        # Isolate the read only. A back-arc strip may copy a neighbouring
        # world thermal age after the plate return, before commit.
        if self.mode=='defer':
            self.world['therm'] = self.prior
        super().commit_surface()


def signature(s,thermal):
    h = hashlib.sha256()
    for pl in s.plates:
        h.update(str(pl.id).encode())
        for k in ('mask','cont','under','thick','sed','rock','cold','arc_load','orog','born','Q','therm'):
            if k!='therm' or thermal:
                h.update(getattr(pl,k).tobytes())
    return h.hexdigest()


def writes(s,region,t):
    g,p = s.g,s.p
    w,j = region.paths['world'][t],region.paths['key'][t]
    labels = ['Australia','Parana','Amazon','Europe','belt']
    masks = {k:np.unique(j[m&(j>=0)]) for k,m in region.masks.items() if k in labels}
    stacks = s.diagnostic['stack']
    reset = s._thermal_resets(s.collided)
    new = s.therm_changed|reset|((stacks>0)&s.world['cont']&np.isfinite(s.prior))
    slots = s.owner_slot
    sites = np.flatnonzero(new & ~s.new_crust)
    vals = s.last[sites]
    keys = s.owner[sites].astype(np.int64)*g.size+s._claim_idx[slots[sites],sites]
    unique,first,inv,n = np.unique(keys,return_index=True,return_inverse=True,return_counts=True)
    last = len(keys)-1-np.unique(keys[::-1],return_index=True)[1]
    lo = thickness_km(s.t-vals[first],p)
    hi = thickness_km(s.t-vals[last],p)
    # Include only survivors, avoiding the columns consumed at the end of this very update.
    live = np.zeros(len(unique),bool)
    for pl in s.plates:
        sel = unique//g.size == pl.id
        live[sel] = pl.mask[unique[sel]%g.size]&pl.cont[unique[sel]%g.size]
    d = np.abs(hi-lo)
    big = (d>.001)&(n>1)
    a = g.area[unique%g.size]/1.e12
    collision = np.bincount(inv,weights=stacks[sites]*g.area[sites])>0
    local = stacks[sites[last]]
    actual = np.bincount(inv,weights=stacks[sites]*g.area[sites])/g.area[unique%g.size]
    x,y = region.x[sites[last]],region.y[sites[last]]
    parts = {k:np.isin(unique,v) for k,v in masks.items()}
    parts.update(world=np.ones(len(unique),bool),belt=(x>=73)&(x<96)&(y>=26)&(y<36))
    for name,m in parts.items():
        q = m&live&collision
        many = q&(n>1)
        delta = d[q&big]
        yield dict(age=t,region=name,sites=int(q.sum()),area=a[q].sum(),many=int(many.sum()),
                   differing=int((q&big).sum()),exposed=a[q&big].sum(),peak=delta.max(initial=0),
                   sum_dL=np.nansum(d[q]*a[q]),gain=a[q]@actual[q],
                   wrong=a[q]@np.abs(actual[q]-local[q]),mismatch=a[q&(abs(actual-local)>1.)].sum())


def inspect_step(age):
    reg = None
    rows = []
    tests = []
    hashes = []
    audits = []
    for mode in ('control','defer','material'):
        s,h,_ = departure(age)
        if reg is None:
            reg = Regions(s.g)
        s.mode = mode
        if mode=='material':
            s.p['collision_lithosphere'] = 'material'
        instrument(s,Phase)
        audit = dict(age=age-1,sites=0,unfunded=0,reset=0,max_error_m=0.,small=0)
        def check(plate,gain,cleared,t,p):
            sel = np.flatnonzero(plate.mask&plate.cont&(gain>0)&np.isfinite(plate.therm))
            old = plate.therm[sel].astype(float)
            paid = gain[sel]
            before = plate.thick[sel].astype(float)-paid
            fresh = np.isin(sel,cleared)
            audit['sites'] += len(sel)
            audit['unfunded'] += int((before<=0).sum())
            audit['small'] += int((before<1000).sum())
            audit['reset'] += int(fresh.sum())
            ORIGINAL(plate,gain,cleared,t,p)
            assert (plate.therm[sel[fresh]]==t).all()
            u = thickness_km(t-old,p)
            ratio = 1.+np.divide(paid,before,out=np.zeros_like(paid),where=before>0)
            expected = np.minimum(u*ratio,np.maximum(u,frame(p)[2]))
            ok = ~fresh
            err = abs(expected[ok]-thickness_km(t-plate.therm[sel[ok]].astype(float),p))*1e3
            audit['max_error_m'] = max(audit['max_error_m'],float(err.max(initial=0.)))
        with patch.object(comp,'_collision_roots',check):
            h,info = forced.drive(s,h,ROOT/'stages',age)
        st = s.state()
        if mode=='control':
            assert digest(st)==reference()[str(age-1)]
            tests.extend(writes(s,reg,age-1))
        if mode=='material':
            assert audit['max_error_m']<1.
            audits.append(audit)
        water(s)
        hashes.append([signature(s,False),signature(s,True),digest(st)])
        w = reg.paths['world'][age-1]
        z = s._surface[1][w]
        for name,use,row in local_metrics(reg,age-1,z):
            a = reg.a[use]/row['area']
            q = w[use]
            Lold = thickness_km(s.t-s.prior[q],s.p)
            Lnew = thickness_km(s.t-s.last[q],s.p)
            rows.append(dict(age=age-1,region=name,mode=mode,sea=s.sea_level,bed=row['z']+s.sea_level,
                             load=s.loading_sea_level,stack=a@s.diagnostic['stack'][q],
                             before=a@Lold,after=a@Lnew,**row))
        del s,h,st
    assert hashes[0][1]==hashes[1][1], 'A deferred surface changed a material field'
    assert hashes[0][0]==hashes[2][0], 'Material mode also changed a solid field'
    assert hashes[1][2]==hashes[2][2], 'Committed fields differ'
    save(OUT/f'phase-{age}.csv',rows)
    save(OUT/f'writes-{age}.csv',tests)
    save(OUT/f'material-{age}.csv',audits)
    print('age, reversed L, max deviation',age,tests[-2],audits[0],flush=True)


def window(age,end,mode,repeat=False):
    def init(s,h,out):
        s.mode = mode
        if mode=='material':
            s.p['collision_lithosphere'] = mode
    suffix = '-refined' if repeat else ''
    simulate(f'phase-{mode}-{age}{suffix}',age,end,initialise=init,observer=Phase,gates=False,
             expect=reference() if mode=='control' else None,
             after=Depth(end),belt=age<=30,keep=(146,145,141,140,20,10),collect_maps=True)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('audit','control','defer','material'))
    p.add_argument('ages',nargs='+',type=int)
    p.add_argument('--repeat',action='store_true')
    a = p.parse_args()
    if a.action=='audit':
        for t in a.ages:
            inspect_step(t)
    else:
        window(*a.ages,a.action,repeat=a.repeat)
