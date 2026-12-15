"""Separate mantle-input diagnostic. Match E3 trench observations to the live flux."""
import argparse
import numpy as np

from planet_grid import contour, cube
from planet_tectonics.motion import BOUNDARY_NODE_H
from planet_tectonics.params import PARAMS
from planet_tectonics.mantle_flow import thermal_mass_excess, SlabRecord
from planet_grid.sphere_graph import CubeSphere
from scripts.historical_start import Driven
from scripts.earth_windows import advance,digest,reference,water
from scripts.earth_window_branch import departure
from scripts.earth_event_atlas import save
from response import DATASET,SINK


def lengths(g,owner):
    # Per-node version of the pass 154 side convention. Checked against plate_lengths.
    _,ids=np.unique(owner,return_inverse=True)
    ids=ids.reshape(owner.shape)
    n,side=g.n,g.n+1
    out=np.zeros(g.size)
    corners=np.array([[0,0],[0,1],[1,0],[1,1]])
    for f,chart in enumerate(g.to_cube(ids)):
        for k in np.unique(chart):
            s,rc=contour._march(contour._smooth((chart==k).astype('f8'),contour.SMOOTH_CELLS),cells=True)
            if not len(s):
                continue
            d=contour.arc_len(cube.directions(f,s[...,0],s[...,1],n),g.radius)
            cr=rc[:,None,:]+corners
            dsq=((cr-s.mean(1)[:,None,:])**2).sum(-1)
            dsq=np.where(chart[cr[...,0],cr[...,1]]==k,dsq,np.inf)
            i=np.argmin(dsq,axis=1)
            use=np.isfinite(dsq[np.arange(len(i)),i])
            r,c=cr[np.arange(len(i)),i][use].T
            node=g.node_of_entry[f*side*side+r*side+c]
            np.add.at(out,node,d[use])
    return out


def flux(t,source,age,speed,length):
    area=length*speed*1e6
    excess=thermal_mass_excess(age,PARAMS['rho_mantle'],PARAMS['rho_water'])
    mass=area*excess
    row=dict(age=int(t),source=source,n=len(mass),km=length.sum()/1.e3,km2=area.sum()/1.e6,
             kg=mass.sum(),old=mass[age>250].sum(),fast=mass[speed>.20].sum(),
             age_myr=area@age/max(area.sum(),1.),mm_yr=np.sum(length*speed)*1.e3/max(length.sum(),1.),
             kg_m2=mass.sum()/max(area.sum(),1.))
    return row,mass


def history():
    data=DATASET/'precheck-p49-e3'
    with np.load(data/'trenches.npz') as a,np.load(data/'ages.npz') as b:
        age=b['age_myr']
        valid=np.isfinite(age)&(a['conv_mm_yr']>0)
        tt,rate,xyz,norm,ds=(a[k] for k in ('t','conv_mm_yr','xyz','n_over','length_km'))
    g=CubeSphere(217)
    rec=SlabRecord(PARAMS['slab_dip_deg'],PARAMS['lm_sink_mm_yr'])
    rows=[]
    for t in range(250,-1,-1):
        use=valid&(tt==t)
        v=rate[use]*1.e-3
        row,mass=flux(t,'E3',age[use],v,ds[use]*1.e3)
        rec.advance(1.,g.radius)
        rec.deposit(xyz[use],norm[use],mass,v,-float(t))
        rec.merge(g,PARAMS['flow_z_cut_km']*1.e3)
        row.update(held=rec.total_mass(),deposited=rec.deposited_kg,exited=rec.exited_kg)
        rows.append(row)
        if t%25==0:
            print(t,round(row['km']),round(row['km2']),row['kg'],row['held'],flush=True)
    with np.load(DATASET/'precheck-p50-geoid/e3_loads.npz') as d:
        for k in ['deposited','held','exited']:
            np.testing.assert_allclose(row[k],float(d[k]),rtol=1.e-10)
    save(SINK/'supply-e3.csv',rows)


class Trace(Driven):
    def _feed_slab_record(self,dt):
        rec=self.mantle.flow.record
        d=rec.deposited_kg
        t=int(dt-self.t)
        g=self.g
        have=hasattr(self,'trench') and hasattr(self,'b_normal')
        mask=(self.trench & ~self.world['cont'] & (self.conv_rate>0) &
              (np.abs(self.b_normal).sum(1)>0) if have else np.zeros(g.size,bool))
        idx=np.flatnonzero(mask)
        rate=self.conv_rate[idx] if have else np.zeros(0)
        age=-t-self.world['born'][idx]
        per=np.full(len(idx),BOUNDARY_NODE_H*np.sqrt(g.area.mean()))
        seg=lengths(g,self.owner) if len(idx) else np.zeros(g.size)
        if have and (t%20==0 or t==1 or t==self.first):
            _,ids=np.unique(self.owner,return_inverse=True)
            test=contour.plate_lengths(g,ids.reshape(self.owner.shape),[mask])[0]
            np.testing.assert_allclose(np.bincount(ids.ravel(),weights=seg*mask),test,atol=1.e-5)
        a,kg=flux(t,'nodes',age,rate,per)
        b,alt=flux(t,'contour',age,rate,seg[idx])
        super()._feed_slab_record(dt)
        np.testing.assert_allclose(rec.deposited_kg-d,a['kg'],rtol=1.e-10)
        self.records=[a,b]
        for row in self.records:
            row.update(held=rec.total_mass(),deposited=rec.deposited_kg,exited=rec.exited_kg)
        self.forcing=dict(cell=idx.astype('i4'),dirn=self.b_normal[idx] if have else np.empty((0,3)),
                          speed=rate,mass=kg,other=alt,age=age,owner=self.owner[idx])

    def _update_rasters(self,*args,**kw):
        # Read the existing exact consumption ledger after this step's return.
        assert self.p['trench_flux']=='consumed'
        initial=getattr(self,'consumed_pending',None)
        x=0. if initial is None else initial.sum()
        super()._update_rasters(*args,**kw)
        for row in self.records:
            row.update(consumed=(self.consumed_pending.sum()-x)/1.e6)


def live(start,until):
    s,h,short=departure(start)
    s.__class__=Trace
    s.first=start
    checks=reference()
    rows=[]
    name=f'supply-{start}'
    out=SINK/name
    out.mkdir(exist_ok=True)
    for t in range(start,until,-1):
        h,_=advance(s,h,short,t)
        assert digest(s.state())==checks[str(t-1)]
        water(s)
        rows.extend(s.records)
        np.savez_compressed(out/f'{t:03}.npz',**s.forcing)
        a,b=s.records
        if t==start or t%10==0 or t-1==until:
            print(t,*[round(x) for x in (a['km'],a['km2'],b['km'],b['km2'],a['consumed'])],
                  f"{a['kg']:.3e}",flush=True)
            save(SINK/(name+'.csv'),rows)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('test',choices=['history','live'])
    parser.add_argument('--start',type=int,default=250)
    parser.add_argument('--until',type=int,default=0)
    args=parser.parse_args()
    (history() if args.test=='history' else live(args.start,args.until))
