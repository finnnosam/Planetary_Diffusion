"""Verify the same one-step timing defect on each mature development state."""
import copy
import json
from unittest.mock import patch

import numpy as np

from planet_grid.paths import OUTPUTS
from planet_tectonics import composition
from planet_tectonics.plates import PlateSim
from planet_tectonics.lithosphere import frame,thickness_km
from scripts.earth_windows import OUT,digest,water
from scripts.earth_event_atlas import save
from scripts import preview_branch as pb
from timing import signature

HOME=OUTPUTS/'planet-calibration'
PREVIEW=HOME/'preview-20261213-215415-061529'
SOURCE=HOME/'sweep-20261213-212058/residual_time-arc'
ORIGINAL=composition._collision_roots


class Read(PlateSim):
    def _update_rasters(self,*a,**kw):
        start=self.world['therm'].copy()
        old=self.tectonic
        super()._update_rasters(*a,**kw)
        self.prepaid=np.where(self._thermal_resets(self.collided),self.t,start)
        j=self.world['therm']
        if self.p['collision_lithosphere']=='material':
            np.testing.assert_array_equal(self.prepaid,j)
            return
        v=self.tectonic-old
        p=self.p
        g=self.g
        touched=(v>0)&self.world['cont']&~self.new_crust&np.isfinite(j)
        w=np.flatnonzero(touched)
        k=self.owner[w]*g.size+self._claim_idx[self.owner_slot[w],w]
        distinct,first,count=np.unique(k,return_index=True,return_counts=True)
        last=len(k)-np.unique(k[::-1],return_index=True)[1]-1
        L=thickness_km(self.t-j[w],p)
        live=np.zeros(len(first),bool)
        for pl in self.plates:
            mask=distinct//g.size==pl.id
            u=distinct[mask]%g.size
            live[mask]=pl.mask[u]&pl.cont[u]
        diff=np.abs(L[first]-L[last])*1.e3
        affected=(diff>1.)&(count>1)&live
        self.audit=dict(credited=int(live.sum()),many=int((live&(count>1)).sum()),
                        differing=int(affected.sum()),km2=g.area[distinct[affected]%g.size].sum()/1.e6,
                        reverse_max_m=diff[affected].max(initial=0.))
        assert affected.any()


def branch(seed):
    src=pb.reference(SOURCE,seed)
    f=PREVIEW/f'seed{seed}.npz'
    assert pb.digest(f)==json.loads(f.with_suffix('.json').read_text())['sha256']
    def original():
        s=pb.restore(f,217,seed,2)
        assert s.t==-40.
        with np.load(src/f't{s.t:+07.1f}.npz') as state:
            pb.check(state,s.state(),seed)
        return s
    # The archived reference cadence is 5 Myr. Keep a separate first-step digest.
    s=original()
    for u in range(5):
        s.step()
        water(s)
        if not u:
            early=digest(s.state())
    with np.load(src/f't{s.t:+07.1f}.npz') as state:
        pb.check(state,s.state(),seed)
    del s
    s=original()
    s.__class__=Read
    s.step()
    assert digest(s.state())==early
    sig=signature(s,False)
    motion=np.array([q.omega(s.g.radius) for q in s.plates])
    control=s._surface[1]
    shadow=copy.copy(s)
    shadow.world={**s.world,'therm':s.prepaid}
    shadow.sea_level=s.loading_sea_level
    z,_,sea=shadow.surface()
    a=s.g.area
    diff=np.abs(z-control)
    assert diff.max()>1.
    row=dict(seed=seed,**s.audit,early_max_m=diff.max(),early_mean_m=a@diff/a.sum(),
             early_km2=a[diff>1.].sum()/1.e6,sea_delta=sea-s.sea_level)
    del s,shadow
    s=original()
    s.__class__=Read
    s.p['collision_lithosphere']='material'
    row.update(roots=0,reset=0,unfunded=0,error_m=0.)
    def audit(plate,gain,cleared,t,p):
        ix=np.flatnonzero(plate.cont&plate.mask&(gain>0.)&np.isfinite(plate.therm))
        L=thickness_km(t-plate.therm[ix].astype(float),p)
        before=plate.thick[ix].astype(float)-gain[ix]
        reset=np.isin(ix,cleared)
        ORIGINAL(plate,gain,cleared,t,p)
        assert np.all(plate.therm[ix[reset]]==t)
        other=~reset
        expected=L+np.divide(gain[ix]*L,before,out=np.zeros_like(L),where=before>0.)
        expected=np.minimum(expected,np.maximum(L,frame(p)[2]))
        difference=abs(thickness_km(t-plate.therm[ix].astype(float),p)-expected)
        row['error_m']=max(row['error_m'],difference[other].max(initial=0.)*1.e3)
        row['roots']+=len(ix)
        row['reset']+=int(reset.sum())
        row['unfunded']+=int((before<=0).sum())
    with patch.object(composition,'_collision_roots',audit):
        s.step()
    assert signature(s,False)==sig
    np.testing.assert_array_equal(motion,np.array([q.omega(s.g.radius) for q in s.plates]))
    np.testing.assert_array_equal(z,s._surface[1])
    assert sea==s.sea_level
    assert row['error_m']<1.
    water(s)
    return row


if __name__=='__main__':
    rows=[]
    for seed in range(1001,1007):
        row=branch(seed)
        rows.append(row)
        print(seed,row['differing'],row['early_max_m'],row['error_m'],flush=True)
        save(OUT/'development.csv',rows)
