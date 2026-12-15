"""Reconstruct the actual donor, spreading and plate-return graph along India and Tibet."""
import argparse
import numpy as np

from planet_tectonics.graphops import nearest_label
from planet_tectonics.crust_kernels import collision_kernel
from planet_grid.fields import nearest_nodes
from scripts.earth_window_read import Steps,instrument
from scripts.earth_windows import OUT,ROOT,CACHE,control
from scripts.earth_event_atlas import coords,save


def distributed(sim,dVc):
    """Invert the exact kernel, retaining the source of each positive arrival."""
    g = sim.g
    src = dVc>0
    receive = sim.world['cont']|src
    nbs = g.nbr
    good = (nbs>=0)&receive[:,None]&receive[nbs]&(sim.owner[:,None]==sim.owner[nbs])
    cost = np.where(good,g.dist,1e30)
    lab,d = nearest_label(np.where(src,np.arange(g.size),-1).astype(np.int64),g.nbr,cost)
    y = np.where(receive&(lab>=0)&(d<1e29),g.area*collision_kernel(d),0.)
    use = y>0
    w = np.bincount(lab[use],weights=y[use],minlength=g.size)
    frac = np.zeros(g.size)
    frac[use] = y[use]/w[lab[use]]
    own = src&(w==0)
    frac[own],lab[own],d[own] = 1.,np.flatnonzero(own),0.
    return lab,d,frac


class Track(Steps):
    def _spread_collision(self,dVc):
        # The kernel runs immediately after pass 1 has incremented burial.
        p,g = self.p,self.g
        assert p['claim_rule']=='nearest' and p['isolated_hidden']=='keep' and p['arc_accretion']
        assert p['continental_sediment'] and p['remap_rule']=='overlap'
        n = g.size
        area = g.area/1e9
        source = []
        lost = []
        for slot,pl in enumerate(self.plates):
            wn = self._forward_nodes(pl)
            gone = pl.mask&(self.owner_slot[wn]!=slot)&(pl.under>p['hidden_steps'])
            if not gone.any():
                continue
            stay = pl.mask&~gone
            ok = g.nbr>=0
            gone &= ~np.where(ok,stay[np.where(ok,g.nbr,0)],True).all(1)
            j = np.flatnonzero(gone)
            lost.append(pl.id*n+j)
            u = wn[j]
            on_land = self.world['cont'][u]
            cont = pl.cont[j]
            a = area[j]
            crust = pl.thick[j].astype(float)
            sed = pl.sed[j].astype(float)
            excess = np.maximum(crust-p['ocean_thick_m'],0.)
            arc = np.where(crust>=p['arc_buoyant_thick_m'],excess,np.minimum(excess,p['arc_accrete_upper_m']))
            source.append(dict(key=j+pl.id*n,impact=u,over=self.owner[u],under=pl.under[j],
                               crust=a*crust*(cont&on_land),cover=a*sed*(cont&on_land),
                               subducted=a*crust*(cont&~on_land),arc=a*arc*(~cont&on_land),
                               scraped=a*sed*p['sediment_accretion']*~cont))
        donors = {k:np.concatenate([q[k] for q in source]) for k in source[0]}
        total = sum(donors[k] for k in ('crust','cover','arc','scraped'))
        supply = np.bincount(donors['impact'],weights=total,minlength=n)
        np.testing.assert_allclose(supply,dVc/1e9,rtol=1e-7,atol=.0001)
        before = super()._spread_collision(dVc)
        origin,distance,fraction = distributed(self,dVc)
        np.testing.assert_allclose(fraction*dVc[origin],before,rtol=1e-9,atol=.001)
        sites = np.flatnonzero(before>0)
        keys = self._claim_idx[self.owner_slot[sites],sites]+self.owner[sites]*n
        keys = np.where(self.new_crust[sites],-1,keys)
        reaches = dict(impact=origin[sites],site=sites,destination=keys,cost_km=distance[sites]/1e3,
                       weight=fraction[sites],incoming=before[sites]/1e9,land=self.world['cont'][sites],
                       disappears=np.isin(keys,np.concatenate(lost)))
        # Keep every edge reaching or originating in the extended belt and all its donors.
        x,y = self.lon,self.lat
        region = (x>=68)&(x<101)&(y>=-2)&(y<45)
        if getattr(self, 'worldwide', False):
            region = np.ones(n, bool)
        mask = region.copy()
        mask[origin[sites[region[sites]]]] = True
        def trim(table):
            m = mask[table['impact']]
            return dict(age=np.full(m.sum(),-int(self.t)),**{k:v[m] for k,v in table.items()})
        self.sources = trim(donors)
        self.reaches = trim(reaches)
        return before


def capture(age,end,worldwide=False):
    folder = OUT/f'collision-{age}'
    folder.mkdir(exist_ok=False)
    parts = []
    def observe(sim,hosts,st):
        if sim.t==-age:
            sim.lon,sim.lat = coords(sim.g.xyz)
            sim.worldwide = worldwide
        else:
            s,e = sim.sources,sim.reaches
            byid = {p.id:k for k,p in hosts.items()}
            n = sim.g.size
            def lookup(a):
                return np.array([byid.get(int(i),-1) for i in a])
            s.update(donor=lookup(s['key']//n),receiving=lookup(s['over']))
            e.update(receiver=lookup(e['destination']//n))
            np.testing.assert_allclose(e['incoming'].sum(),sum(s[k].sum() for k in ('crust','cover','arc','scraped')),
                                       rtol=1e-7)
            parts.append((s,e))
        instrument(sim,Track)
        if sim.t%5==0:
            print('collision',-sim.t,flush=True)
    control(age,end,observe)
    for index,name in enumerate(('donors','deliveries')):
        data = {k:np.concatenate([item[index][k] for item in parts]) for k in parts[0][index]}
        np.savez_compressed(folder/f'{name}.npz',**data)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--age',type=int,default=30)
    p.add_argument('--until',type=int,default=15)
    p.add_argument('--worldwide',action='store_true')
    a=p.parse_args()
    capture(a.age,a.until,a.worldwide)
