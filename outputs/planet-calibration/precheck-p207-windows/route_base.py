"""Do shallow basins aggrade on a sea surface which is too low during routing?"""
import argparse
import copy
import json
from time import perf_counter
import numpy as np

from planet_tectonics.isostasy import sea_level_for_volume
from scripts.earth_event_atlas import save
from scripts.earth_windows import OUT,reference,digest,forced,ROOT,water
from scripts.earth_window_branch import departure,simulate
from scripts.earth_window_read import Regions,Steps,instrument
from scripts.earth_window_floor import Depth,local_metrics


class Substep(Steps):
    """Only refresh the routing surface. No edits to the erosion/transport laws."""
    def _erosion_substep(self,i,thick,y,base,z):
        if i==0:
            self.first=base
            self.offset=0.
            self.start=self.level=self.sea_level
            self.seas=[self.level]
            return
        if self.approach=='ordinary':
            return
        f=copy.copy(self)
        f.sea_level=self.level
        cut=np.minimum(y,0.)
        # As in _erode_column the oceanic basement can only give what it has.
        cut=np.where(self.world['cont'],cut,np.maximum(cut,-thick))
        current,sh,self.level=f.surface(thick+cut,np.maximum(y,0.))
        self.seas.append(self.level)
        if self.approach=='sea':
            self.offset=self.start-self.level
            return self.first+self.offset
        if self.approach!='bed':
            raise ValueError(self.approach)
        new=current-np.where(y>0.,sh,y)
        self.offset=new-self.first
        return new

    def _erode(self,thick):
        cut,deposit=super()._erode(thick)
        d=self.diagnostic
        assert self.sea_level==self.start
        self.raw=self.z_last+self.erode_dz+self.start
        self.mechanical=sea_level_for_volume(self.raw,self.g.area,self.p['water_volume_km3']*1.e9)
        if self.detail:
            self.rebalanced,self.rebalanced_bulk,self.pressure=self.surface(thick+cut,self.world['sed']+deposit)
        self.solid=(cut+deposit)@self.g.area/1.e9
        self.removed=-cut@self.g.area/1.e9
        self.total=deposit@self.g.area/1.e9
        self.pre=self.z_last.copy()
        return cut,deposit

    def commit_surface(self):
        if self.approach!='ordinary':
            # Preserve the usual one-solve loading lag on the last updated level.
            assert not self.p['basin_to_continent']
            self.sea_level=self.level
        return super().commit_surface()


def measure(s,reg,history,seconds):
    g=s.g
    t=int(-s.t)
    watch=reg.paths['world'][t]
    z=s._surface[1]
    h=s.pre+s.erode_dz
    # erode_dz always uses the original base for solid accounting.
    # The routing kernels finished on the latest substep's base.
    last=h+s.offset
    label=dict(age=t,method=s.approach,steps=s.p['erosion_substeps'],arm=history,
               before=s.start,last=s.level,sea=s.sea_level,gap=s.sea_level-s.level,
               placed=s.mechanical-s.start,cut=s.removed,gain=s.total,solid=s.solid,
               elapsed=seconds,peak=z.max())
    if s.detail:
        label.update(pressure=s.pressure-s.mechanical,final=s.sea_level-s.pressure)
    water(s)
    assert abs(s.solid)<1.
    for name,m,row in local_metrics(reg,t,z[watch]):
        i=watch[m]
        a=reg.a[m]
        def under(x):
            return a@(x[i]<=0.)
        q=dict(region=name,**label,**row,pre=a@s.pre[i]/a.sum(),rise=a@s.erode_dz[i]/a.sum(),
          change=a@(z-h)[i]/a.sum(),sea_drop=s.start-s.sea_level,raw=under(h),
          adjusted=under(s.raw-s.mechanical),old=under(s.pre),submerged=a@((h[i]>0.)&(z[i]<=0.)),
          emerged=a@((h[i]<=0.)&(z[i]>0.)),before_50=under(s.pre+50.),below_50=under(z+50.),
          shallow=a@((z[i]<=0.)&(z[i]>-50.)),end_route=under(last),z_route=a@last[i]/a.sum(),
          down=a@((last[i]>0.)&(z[i]<=0.)),up=a@((last[i]<=0.)&(z[i]>0.)),
          final_error=a@np.abs(last[i]-z[i])/a.sum())
        if s.detail:
            q['flex']=under(s.rebalanced)
        yield q


def single(t,methods,counts,prefix):
    reg=None
    rows=[]
    ref=reference()
    for n in counts:
        for method in methods:
            s,hosts,_=departure(130 if t==129 else t)
            if t==129:
                hosts,_=forced.drive(s,hosts,ROOT/'stages',130)
                assert digest(s.state())==ref['129']
            if reg is None:
                reg=Regions(s.g)
            instrument(s,Substep)
            s.p['erosion_substeps']=n
            s.approach=method
            s.detail=True
            start=perf_counter()
            hosts,info=forced.drive(s,hosts,ROOT/'stages',t)
            seconds=perf_counter()-start
            if method=='ordinary' and n==4:
                assert digest(s.state())==ref[str(t-1)]
            rows.extend(measure(s,reg,'control',seconds))
            print(t,method,n,'sea',*(round(v,3) for v in [s.start,s.level,s.mechanical,s.pressure,s.sea_level]),flush=True)
            save(OUT/f'{prefix}-{t}.csv',rows)
            del s,hosts


def path(t,until,mode,method,steps,draw=0):
    depth=Depth(until)
    series=[]
    start=perf_counter()
    def init(s,h,out):
        if draw:
            from future import redraw
            info=redraw(s,draw,False)
            assert info==json.loads((OUT/f'redraw-{t}-{draw}/conditioning.json').read_text())
            (out/'conditioning.json').write_text(json.dumps(info))
    def before(s,h,age):
        nonlocal start
        start=perf_counter()
        s.approach=method
        s.detail=False
        s.p['erosion_substeps']=steps
        if mode=='continuous':
            s.p['mantle_water_rule']=mode
    def after(s,h,st,row,out):
        seconds=perf_counter()-start
        depth(s,h,st,row,out)
        if s.t>-t:
            series.extend(measure(s,depth.reg,mode,seconds))
            if -s.t%5==0 or s.t==-until:
                save(out/'route.csv',series)
    name=f'route-{t}-{mode}-{method}-{steps}'+(f'-{draw}' if draw else '')
    simulate(name,t,until,initialise=init,before=before,after=after,observer=Substep,
             gates=False,keep=(40,30,20,10),stride=2,collect_maps=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['single','path'])
    p.add_argument('ages',type=int,nargs='+')
    p.add_argument('--steps',type=int,nargs='+',default=[4])
    p.add_argument('--until',type=int,default=0)
    p.add_argument('--prefix',default='route')
    p.add_argument('--mode',default='control',choices=['control','continuous'])
    p.add_argument('--methods',nargs='+',choices=['ordinary','sea','bed'])
    p.add_argument('--draws',type=int,nargs='+',default=[0],choices=range(7))
    a=p.parse_args()
    for t in a.ages:
        if a.action=='single':
            single(t,a.methods or ['ordinary','sea','bed'],a.steps,a.prefix)
        else:
            for method in a.methods or ['bed']:
                for n in a.steps:
                    for draw in a.draws:
                        path(t,a.until,a.mode,method,n,draw)
