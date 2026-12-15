"""Small collision logs for the prescribed Earth windows."""
import numpy as np

from planet_grid.fields import nearest_nodes
from scripts.earth_event_atlas import coords,save
from scripts.earth_event_ranges import LONGITUDES, velocities, contact
from scripts.earth_windows import ROOT


class Belt:
    def __init__(self, g):
        self.g = g
        self.steps = []
        self.slices = []
        self.x, self.y = coords(g.xyz)
        self.nodes = np.flatnonzero((self.x>=72)&(self.x<97)&(self.y>=5)&(self.y<42))

    def add(self, sim, hosts, st, arm, *, root=ROOT):
        t = int(-sim.t)
        g,x,y = self.g,self.x,self.y
        a = g.area/1e9
        d = sim.diagnostic
        plates = sorted(sim.plates,key=lambda p:p.id)
        ids = np.array([p.id for p in plates])
        host = {p.id:k for k,p in hosts.items()}
        host.update(getattr(sim,'remnants',{}))
        label = np.array([host[i] for i in ids])
        v = velocities(g,dict(**st,ids=ids,host=label),t,root=root)
        u = np.searchsorted(ids,sim.owner)
        np.testing.assert_array_equal(ids[u],sim.owner)
        z = sim._surface[1]
        c = sim.world['cont']
        region = (y>=5)&(y<40)
        plate_at = label[u]
        buried = np.zeros(g.size)
        moved = np.zeros(g.size)
        for p in plates:
            j = np.flatnonzero(p.mask & p.cont & (p.under>0))
            w = nearest_nodes(g,g.xyz[j]@p.Q.T)
            np.add.at(buried,w,a[j]*p.thick[j])
        if sim.moves:
            dst = np.concatenate(sim.moves,axis=1)[1]
            for p in plates:
                j = dst[dst//g.size==p.id]%g.size
                if len(j):
                    w = nearest_nodes(g,g.xyz[j]@p.Q.T)
                    np.add.at(moved,w,a[j]*1e3)
        for lon in LONGITUDES:
            transect = (x>=lon-2)&(x<lon+2)
            band = transect&(y>=26)&(y<36)
            peak = np.argmax(np.where(band,d['pre'],-np.inf))
            high = np.argmax(np.where(band,z,-np.inf))
            row = dict(age=t,arm=arm,lon=lon,**contact(g,v,lon),sea=sim.sea_level,pre_sea=d['presea'],
                       pre_node=peak,pre_lat=y[peak],pre_peak=d['pre'][peak],post_same=z[peak],
                       pre_cut=d['cut'][peak],pre_deposit=d['deposit'][peak],pre_crust=d['deformed'][peak],
                       peak=z[high],peak_lat=y[high],high=g.area[band&(z>=4000)].sum()/1e12,
                       peak_crust=sim.world['thick'][band].max(),peak_host=plate_at[high])
            for k,ok in [('wide',region&transect),('south',region&transect&(y<26)),
                         ('belt',band),('north',region&transect&(y>=36))]:
                m = ok&c
                row[k+'_area'] = g.area[m].sum()/1e12
                row[k+'_buried'] = buried[ok].sum()
                row[k+'_transfer'] = moved[ok].sum()
                row[k+'_crust'] = a[m]@sim.world['thick'][m]
                row[k+'_sed'] = a[m]@sim.world['sed'][m]
                for key in ['arrival','stack','rift','flow','cut','deposit']:
                    row[k+'_'+key] = a[m]@d[key][m]
                other = d['deformed'][m]-d['gather'][m]-d['rift'][m]-d['flow'][m]
                row[k+'_other'] = a[m]@other
                row[k+'_unread'] = a[ok&sim.new_crust]@d['stack'][ok&sim.new_crust]
            self.steps.append(row)
        data = {key:d[key] for key in ['pre','gather','deformed','cut','deposit','arrival','stack','flow']}
        data.update(z=z,crust=sim.world['thick'],cover=sim.world['sed'],dynamic=sim.dyn,
                    host=plate_at,cont=c,buried=buried,transfer=moved)
        self.slices.append(dict(age=t,**{k:v[self.nodes].astype('f4') for k,v in data.items()}))

    def write(self,folder,tag):
        if not self.steps:
            return
        save(folder/f'contacts-{tag}.csv',self.steps)
        np.savez_compressed(folder/f'belt-{tag}.npz',nodes=self.nodes,
                            **{k:np.stack([s[k] for s in self.slices]) for k in self.slices[0]})
