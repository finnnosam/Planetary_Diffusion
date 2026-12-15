"""Prescribed moving experiment. Incremental flexural response to the unchanged mantle stress."""
import argparse
import copy
from time import perf_counter
import numpy as np

from planet_tectonics.isostasy import sea_level_for_volume
from scripts.earth_window_branch import simulate
from scripts.earth_window_floor import Depth
from scripts.earth_window_read import Steps
from scripts.earth_event_atlas import save
from water_balance import fast


class Elastic(Steps):
    """Isolate one changed response using the very same zero-pressure column solver."""

    def _solve_pressure(self,thick,sed):
        p=self.p
        a=self.dyn
        load=self.sea_level
        f=copy.copy(self)
        f.dyn=np.zeros_like(a)
        f.p={**p,'water_volume_km3':None}
        bare,bulk,level=super(Elastic,f).surface(thick,sed)
        assert level is None and self._continuous_mantle()
        rm,rw=p['rho_mantle'],p['rho_water']
        base=bare-load
        y=fast(base,a,rm,rw,self.flex_dry,self.flex_wet,'two')
        h=y+load
        sea=sea_level_for_volume(h,self.g.area,p['water_volume_km3']*1e9)
        return h-sea,bulk,sea,y-base

    def surface(self,thick=None,sed=None):
        return self._solve_pressure(thick,sed)[:3]

    def _elevation_with_sediment(self,thick=None,sed=None):
        z,sh,self.sea_level,self.increment=self._solve_pressure(thick,sed)
        return z,sh

    def _mantle_displacement(self,elevation,sea,loading):
        return self.increment


def run(start,end):
    depth=Depth(end)
    metrics=[]
    clock=perf_counter()
    def before(s,h,t):
        nonlocal clock
        clock=perf_counter()
        s.p['mantle_water_rule']='continuous'
    def after(s,h,st,row,out):
        depth(s,h,st,row,out)
        if s.t>-start:
            elapsed=perf_counter()-clock
            np.testing.assert_array_equal(s.dyn.astype('f4'),st['dynamic_topography_air_m'])
            np.testing.assert_array_equal(s.increment.astype('f4'),st['dynamic_topography_m'])
            if s.t in (-start+1,-30,-20,-10,-end):
                f=copy.copy(s)
                f.sea_level=s.loading_sea_level
                np.testing.assert_array_equal(f.surface()[0],s._surface[1])
                base=s._surface[1]+s.sea_level-s.loading_sea_level-s.increment
                rm,rw=s.p['rho_mantle'],s.p['rho_water']
                r=s.flex_dry.deflection(rm*s.dyn+rw*(np.minimum(base+s.increment,0.)-
                                                  np.minimum(base,0.)))-s.increment
                peak=abs(r).max()
                err=np.average(abs(r),weights=s.g.area)
            else:
                peak=err=np.nan
            metrics.append(dict(age=-s.t,elapsed=elapsed,mae=err,largest=peak))
        if s.t==-end:
            save(out/'balance.csv',metrics)
    simulate(f'water-{start}-elastic',start,end,before=before,after=after,observer=Elastic,
             gates=False,collect_maps=True,keep=(210,114,30,20,10),stride=2)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('age',type=int)
    p.add_argument('until',type=int)
    args=p.parse_args()
    run(args.age,args.until)
