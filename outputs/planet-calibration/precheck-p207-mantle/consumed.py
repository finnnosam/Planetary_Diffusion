"""Independent slab-source audit from the actual consumption of ocean floor.

A material address is followed for its last continuous run below another
plate. An unobserved entry stays unobserved. Nothing is fed back to the run.
"""
import argparse
import numpy as np
from planet_grid.fields import nearest_nodes
from planet_tectonics.mantle_flow import thermal_mass_excess
from scripts.historical_start import Driven
from scripts.earth_windows import digest,reference,advance,water
from scripts.earth_window_branch import departure
from scripts.earth_event_atlas import save
from response import SINK


class Observe(Driven):
    def _update_rasters(self,dthick,idx,*args,**kw):
        g=self.g
        p=self.p
        assert p['trench_flux']=='consumed'
        initial=getattr(self,'consumed_pending',None)
        sent=np.zeros(g.size) if initial is None else initial.copy()
        baseline=sent.sum()
        prior=self.watch
        self.watch={}
        events=[]
        for i,q in enumerate(self.plates):
            wn=self._forward_nodes(q)
            hidden=q.mask&(self.owner_slot[wn]!=i)
            if p['claim_rule']=='coverage':
                hidden &= ~self._read_by_own(i,idx)
                hidden &= ~(q.cont & ~self.world['cont'][wn])
            gone=hidden & (q.under>=p['hidden_steps'])
            if p['isolated_hidden']=='keep' and gone.any():
                # Use the simultaneous status before any isolated exceptions.
                inner=np.flatnonzero(gone)
                nb=g.nbr[inner]
                surround=((q.mask&~gone)[nb] | (nb<0)).all(axis=1)
                gone[inner[surround]]=False
            keys=np.flatnonzero(hidden&~q.cont)
            if not len(keys):
                continue
            now=-int(self.t)
            N=len(keys)
            since=np.full(N,now,dtype=np.int32)
            old=wn[keys].astype('i4')
            prev=np.full(N,-1,np.int32)
            prior_steps=q.under[keys].astype('i4')
            fresh=prior_steps==0
            if q.id in self.rot and fresh.any():
                prev[fresh]=nearest_nodes(g,g.xyz[keys[fresh]]@self.rot[q.id].T)
            if q.id in prior:
                ix,t,c,b,age=prior[q.id]
                m,a,j=np.intersect1d(keys,ix,assume_unique=True,return_indices=True)
                keep=(prior_steps[a]>0)&(age[j]==q.born[m])
                a,j=a[keep],j[keep]
                since[a],old[a],prev[a]=t[j],c[j],b[j]
            use=gone[keys]
            future=~use
            self.watch[q.id]=tuple(v[future] for v in (keys,since,old,prev,q.born[keys]))
            if not use.any():
                continue
            k=keys[use]
            w=wn[k]
            np.add.at(sent,w,g.area[k])
            age=self.t-q.born[k].astype(float)
            assert np.all(np.isfinite(age)) and np.all(age>=0.)
            mass=g.area[k]*thermal_mass_excess(age,p['rho_mantle'],p['rho_water'])
            events.append(dict(site=k.astype('i4'),node=w.astype('i4'),over=self.owner[w].astype('i4'),
                 down=np.full(len(k),q.id,np.int32),age=age.astype('f4'),area=g.area[k],kg=mass,
                 under=(prior_steps[use]+1).astype('i4'),first=since[use],start=old[use],previous=prev[use]))
        super()._update_rasters(dthick,idx,*args,**kw)
        np.testing.assert_array_equal(self.consumed_pending,sent)
        self.events_read={v:np.concatenate([e[v] for e in events]) for v in events[0]} if events else {}
        if events:
            np.testing.assert_allclose(self.events_read['area'].sum(),
                                      sent.sum()-baseline,rtol=1.e-11)


def export(s,folder,t):
    e=s.events_read
    pick=(s.trench & ~s.world['cont'] & (s.conv_rate>0) &
          (np.abs(s.b_normal).sum(1)>0) & (s.b_other>=0))
    tr=np.flatnonzero(pick)
    np.savez_compressed(folder/f'{t:03}.npz',**e,cell=tr.astype('i4'),
                        owner=s.owner[tr].astype('i4'),other=s.b_other[tr].astype('i4'),
                        dirn=s.b_normal[tr],speed=s.conv_rate[tr])
    if not e:
        return dict(age=t,sites=0,km2=0.,kg=0.,long=0.,unseen=0.,past=0.)
    mass=e['kg']
    return dict(age=t,sites=len(mass),km2=e['area'].sum()/1.e6,kg=mass.sum(),
                long=mass[e['under']>4].sum(),unseen=mass[e['previous']<0].sum(),
                past=mass[e['age']>250].sum())


def run(start,stop):
    s,h,stages=departure(start)
    s.__class__=Observe
    s.watch={}
    hashes=reference()
    folder=SINK/f'removed-{start}'
    folder.mkdir(exist_ok=True)
    rows=[]
    assert digest(s.state())==hashes[str(start)]
    s.events_read={}
    if hasattr(s,'trench'):
        export(s,folder,start)
    for t in range(start,stop,-1):
        s.rot={x.id:x.Q.copy() for x in s.plates}
        h,_=advance(s,h,stages,t)
        assert digest(s.state())==hashes[str(t-1)]
        water(s)
        row=export(s,folder,t-1)
        rows.append(row)
        if t==start or t%10==0 or t-1==stop:
            print(t-1,row['sites'],round(row['km2']),f"{row['kg']:.4g}",
                  'unseen',round(row['unseen']/max(1.,row['kg']),4),flush=True)
            save(SINK/f'removed-{start}.csv',rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--start',type=int,default=250)
    p.add_argument('--until',type=int,default=0)
    args=p.parse_args()
    run(args.start,args.until)
