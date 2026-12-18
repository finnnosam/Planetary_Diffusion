"""Experimental mantle replacement at the verified 42 Ma local-contact checkpoint."""
import sys
from unittest.mock import patch
import numpy as np
from run245 import replay, Events, moments
from flow245 import OUT, PATHS, mf, data, DIP, R, save
from earth244 import run242, prior, forced, records
from verify244 import restart


class Record(mf.SlabRecord):
    """The free mantle stores concentrations. The incoming inventory stores pending crossings."""
    def __init__(self):
        super().__init__()
        d = data('local')
        self.events = Events('local',{k:d[k][d['confirmation']>=42] for k in
            ('confirmation','burial','mass','area','pos','direction','speed','cross')})
        self.deposited_kg = self.events.d['mass'].sum()
        self.driver = replay('local','volumepartial',coupled=self.events)
        self.rows = []
        self.advance(1.,R,arrival=-42)

    def advance(self,dt_myr,radius,*,arrival):
        t,self.g,self.c,row = next(self.driver)
        assert t==-arrival and dt_myr==1. and radius==R
        self.t = t
        self.rows.append(row)
        self.exited_kg = row['upper_exit']+row['lower_exit']
        np.testing.assert_allclose(self.total_mass()+self.exited_kg,self.deposited_kg,rtol=1.e-11)
        if t==0:
            save(OUT/'coupled-transport.csv',self.rows)

    def total_mass(self):
        e = self.events
        return e.d['mass'][e.enter<self.t].sum()+(self.c*self.g.volume).sum()

    def merge(self,graph,z_cut):
        # Lower anomalies already share finite volumes.
        assert graph.radius==R and z_cut==300e3

    def layer_loads(self,z_cut,n_layers,radius,lmax,nthreads=1,factor=None):
        assert z_cut==300e3 and n_layers==51 and radius==R and lmax==31
        return moments(self.g,self.events,self.c,self.t,31,'partial')[0]


def capture(record,xyz,dirn,mass,speed_m_yr,t):
    # Pass 234's observer just saved this step's irreversible positive debits.
    e = record.events
    with np.load(prior.replay.OUT/f'loss-{int(record.t):03}.npz') as f:
        np.testing.assert_array_equal(f['mass'],mass[mass>0])
        if not len(f['mass']):
            return
        a = 660e3/np.tan(DIP)/R
        new = dict(confirmation=np.full(len(f['mass']),record.t),burial=-f['entry'],
                   cross=np.cos(a)*f['pos']+np.sin(a)*f['direction'])
        for k,old in e.d.items():
            e.d[k] = np.concatenate((old,new[k] if k in new else f[k]))
        record.deposited_kg += f['mass'].sum()
    e.clocks()
    e.bins = record.g.bin(e.d['cross'])


def branch(name):
    path = OUT/name
    if (path/'replay-42.jsonl').exists():
        raise FileExistsError(path)
    def restore(age,folder):
        sim,hosts,short = restart('local',age,folder)
        if name=='coupled':
            f = sim.mantle.flow
            rec = Record()
            np.testing.assert_allclose(rec.deposited_kg,f.record.deposited_kg,rtol=1.e-11)
            # Keep the complete departure state, including its slab inventory,
            # intact until the first step requests mantle transport.
            feed = sim._feed_slab_record
            def first(dt):
                f.record = rec
                sim._feed_slab_record = feed
                return feed(dt)
            sim._feed_slab_record = first
        return sim,hosts,short
    with patch.multiple(run242,OUT=OUT,FULL=PATHS['local'],restore=restore), \
         patch.object(forced,'save_checkpoint'), \
         patch.object(prior.replay,'DEPOSIT',capture if name=='coupled' else prior.replay.DEPOSIT):
        run242.run(42,0,'raster',name)
    if name=='control':
        log = records(PATHS['local'],[250])
        for t,r in records(path,[42]).items():
            assert r['digest']==log[t]['digest'] and r['supply']==log[t]['supply']


if __name__=='__main__':
    assert sys.argv[1] in ('control','coupled')
    branch(sys.argv[1])
