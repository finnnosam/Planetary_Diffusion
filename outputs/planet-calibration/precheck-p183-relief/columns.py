"""Read initial fields at current overlap contributors. Track host moves and collision exposure."""
from collections import defaultdict
import sys
import numpy as np
from scripts import earth_forced
from planet_reviews.geography import marine_surface

AGES = (240,230,220,210)


class Columns:
    def __init__(self,s):
        self.s = s
        n = s.g.size
        assert s.p['remap_rule']=='overlap' and s.p['return_transfer']=='read'
        self.origin = defaultdict(lambda:np.full(n,-1,dtype=np.int32))
        self.moved = defaultdict(lambda:np.zeros(n,bool))
        self.hit = defaultdict(lambda:np.zeros(n,bool))
        self.transfer = defaultdict(lambda:np.zeros(n))
        self.deposit = defaultdict(lambda:np.zeros(n))
        self.track = (self.origin,self.moved,self.hit,self.transfer,self.deposit)
        self.sources = dict(thick=s.world['thick'].copy(),sed=s.world['sed'].copy(),
                            thermal=s.t-s.world['therm'],dyn=s.dyn.copy(),
                            z=s.state()['elevation_m'].copy())
        self.sources['marine'] = marine_surface(self.sources['z'],s.g)[0]
        for p in s.plates:
            self.origin[p.id][p.mask & p.cont] = np.flatnonzero(p.mask & p.cont)
        self.change = earth_forced.change_host
        earth_forced.change_host = self.move
        self.rift = s._rift
        self.spread = s._spread_collision
        s._rift = self.capture
        s._spread_collision = self.delivery

    def move(self,*args):
        def returned(frame,event,volume):
            if event!='return' or frame.f_code is not self.change.__code__ or not volume:
                return
            d = frame.f_locals
            a,b = d['src'],d['dst']
            i,j = d['old'],d['new']
            assert np.isclose(self.s.g.area[i].sum(),volume)
            for v in self.track:
                v[b.id][j] = v[a.id][i]
            self.moved[b.id][j] = True
            self.transfer[b.id][j] += b.thick[j].astype(float)-a.thick[i]
            self.origin[a.id][i] = -1
        previous = sys.getprofile()
        sys.setprofile(returned)
        try:
            return self.change(*args)
        finally:
            sys.setprofile(previous)

    def prune(self):
        for p in self.s.plates:
            self.origin[p.id][~(p.mask & p.cont)] = -1

    def capture(self):
        s = self.s
        self.prune()
        if -s.t in AGES:
            keys = [*self.sources,'known','hit','moved','transfer','deposit']
            out = self.fields = {k:np.zeros(s.g.size) for k in keys}
            for slot,p in enumerate(s.plates):
                ws,js,weight = s._tent[slot]
                use = s.world['cont'][ws]
                ws,js,weight = ws[use],js[use],weight[use]
                i = self.origin[p.id][js]
                w = np.where(i>=0,weight,0.)
                out['known'][ws] = w.sum(1)
                for k,v in self.sources.items():
                    out[k][ws] = (np.where(i>=0,v[i],0.)*w).sum(1)
                for k,v in zip(('moved','hit','transfer','deposit'),self.track[1:],strict=True):
                    out[k][ws] = (v[p.id][js]*w).sum(1)
            out['matched'] = out['known']>1-1.e-8
            assert np.isfinite(out['thermal'][out['matched']]).all()
        return self.rift()

    def delivery(self,incoming):
        # Volume enters the nearest read plate site, visible at next composition.
        caller = sys._getframe(1).f_locals
        volume = self.spread(incoming)
        s = self.s
        loc = np.flatnonzero((volume>0)&~s.new_crust)
        total = 0.
        for k,(p,gone) in enumerate(zip(s.plates,caller['consumed'],strict=True)):
            w = loc[s.owner_slot[loc]==k]
            j = caller['idx'][k,w]
            self.hit[p.id][j] = True
            np.add.at(self.deposit[p.id],j,volume[w]/s.g.area[j])
            self.origin[p.id][gone] = -1
            total += volume[w].sum()
        np.testing.assert_allclose(total+volume[s.new_crust].sum(),incoming.sum(),rtol=1e-9)
        return volume

    def save(self,folder):
        s = self.s
        extra = {'current_'+k:s.world[k] for k in ('thick','sed','therm','cont','born','arc_load') if k in s.world}
        np.savez_compressed(folder/f'{int(-s.t)}.npz',**self.fields,**extra,current_dyn=s.dyn,
                            current_z=s._surface[1],loading=s.loading_sea_level,sea=s.sea_level)
