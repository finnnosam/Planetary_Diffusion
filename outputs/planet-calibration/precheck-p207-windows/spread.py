"""Test dependence on tiny collision neighbours and linear delivery by distance band."""
import argparse
import heapq
import numpy as np

from planet_grid.jit import njit
from planet_tectonics.crust_kernels import COLLISION_KERNEL_KM
from scripts.earth_windows import OUT,CACHE,ROOT,forced,reference,digest,water
from scripts.earth_window_read import Steps, instrument
from scripts.earth_window_branch import simulate
from scripts.earth_event_atlas import coords,save
from collision import distributed

# Fractions by distance to continental collision from journal 86.
BAND = np.array([.26,.15,.11,.07,.05,.06,.08,.07,.06,.03,.05,.01])


@njit(cache=True)
def additive(volume,owner,cont,nbr,dist,area,edges,share):
    n = len(volume)
    seen = np.full(n,-1)
    done = np.full(n,-1)
    nearest = np.empty(n)
    cells = np.empty(n,np.int64)
    band = np.empty(n,np.int64)
    weights = np.zeros(len(share))
    out = np.zeros(n)
    for i in range(n):
        if volume[i]<=0.:
            continue
        queue = [(0.,i)]
        used = 0
        seen[i],nearest[i] = i,0.
        weights[:] = 0.
        while queue:
            cost,j = heapq.heappop(queue)
            if done[j]==i:
                continue
            done[j] = i
            k = np.searchsorted(edges,cost,side='right')-1
            weights[k] += area[j]
            band[used] = k
            cells[used] = j
            used += 1
            for jj in range(nbr.shape[1]):
                m = nbr[j,jj]
                if m<0 or done[m]==i or not cont[m] or owner[i]!=owner[m]:
                    continue
                new = cost+dist[j,jj]
                if new<edges[-1] and (seen[m]!=i or new<nearest[m]):
                    seen[m],nearest[m] = i,new
                    heapq.heappush(queue,(new,int(m)))
        fraction = 0.
        for k in range(len(weights)):
            if weights[k]>0:
                fraction += share[k]
        for q in range(used):
            j = cells[q]
            k = band[q]
            out[j] += volume[i]*area[j]/weights[k]*share[k]/fraction
    return out


def by_mass(s,a):
    g = s.g
    return additive(a,s.owner.astype(np.int64),s.world['cont'],g.nbr.astype(np.int64),
                    g.dist,g.area,COLLISION_KERNEL_KM*1e3,BAND)


def metrics(s,fields,d,kind):
    g = s.g
    x,y = coords(g.xyz)
    result = []
    for area,lon in [('global',0),('section',77),('section',85),('section',92),('belt',0)]:
        if area=='global':
            m = np.ones(g.size,bool)
        elif area=='belt':
            m = (x>=73)&(x<96)&(y>=26)&(y<36)
        else:
            m = (x>=lon-2)&(x<lon+2)&(y>=5)&(y<40)
        for label,v in fields.items():
            height = v/g.area
            row = dict(age=int(-s.t),kernel=kind,field=label,region=area,lon=lon,km3=v[m].sum()/1e9,
                       high_km3=v[m&(height>10000)].sum()/1e9,peak=height[m].max(),
                       near=v[m&(d<100e3)].sum()/1e9,far=v[m&(d>1200e3)].sum()/1e9,
                       unread=v[m&s.new_crust].sum()/1e9)
            j = s._claim_idx[s.owner_slot,np.arange(g.size)]
            pl_keys = s.owner.astype(np.int64)*g.size+j
            q = (v>0)&~s.new_crust&m
            keys,idx = np.unique(pl_keys[q],return_inverse=True)
            extra = np.bincount(idx,weights=v[q])/g.area[keys%g.size] if len(keys) else np.zeros(0)
            row['raster_peak'] = extra.max(initial=0.)
            row['raster_high'] = extra@((extra>10000)*g.area[keys%g.size])/1e9
            result.append(row)
    return result


class Ring(Steps):
    def _spread_collision(self,dVc):
        self.diagnostic['arrival'] = dVc/self.g.area
        spread = by_mass(self,dVc)
        np.testing.assert_allclose(spread.sum(),dVc.sum(),rtol=1e-7)
        book = self.erosion_totals
        book['collision_spread_m3'] = book.get('collision_spread_m3',0.)+float(np.abs(spread-dVc).sum()/2)
        return spread


class Sensitivity(Steps):
    def _spread_collision(self,dVc):
        g = self.g
        baseline = super()._spread_collision(dVc)
        before = self.erosion_totals.copy()
        lab,d,f = distributed(self,dVc)
        additive_out = by_mass(self,dVc)
        x,y = coords(g.xyz)
        belt = (x>=70)&(x<100)&(y>=5)&(y<40)
        # A perturbation seven orders of magnitude below the volume being routed.
        src = (dVc>0)&belt&self.world['cont']
        candidates = np.unique(g.nbr[src])
        candidates = candidates[(candidates>=0)&(dVc[candidates]==0)&self.world['cont'][candidates]]
        eps = np.zeros(g.size)
        eps[candidates] = 1.e-7*dVc[src].sum()/len(candidates)
        small = super()._spread_collision(dVc+eps)
        same = by_mass(self,dVc+eps)
        np.testing.assert_allclose(same,additive_out+by_mass(self,eps),rtol=1.e-7,atol=.001)
        self.tiny = dict(source=dVc[src].sum()/1e9,additional=eps.sum()/1e9,
                         baseline_change=abs(small-baseline).sum()/2e9,
                         additive_change=abs(same-additive_out).sum()/2e9,
                         sites=len(candidates))
        self.results = metrics(self,dict(original=baseline,perturbed=small),d,'earth')
        self.results += metrics(self,dict(original=additive_out,perturbed=same),d,'additive')
        # Split out crust consumed at a continental contact. Other source classes remain on their own.
        cont = np.zeros(g.size)
        for k,pl in enumerate(self.plates):
            wn = self._forward_nodes(pl)
            gone = pl.mask&(pl.under>self.p['hidden_steps'])&(self.owner_slot[wn]!=k)
            if not gone.any():
                continue
            ok = g.nbr>=0
            stay = pl.mask&~gone
            gone &= ~np.where(ok,stay[np.where(ok,g.nbr,0)],True).all(1)
            j = np.flatnonzero(gone&pl.cont&self.world['cont'][wn])
            np.add.at(cont,wn[j],g.area[j]*pl.thick[j].astype(float))
            np.add.at(cont,wn[j],g.area[j]*pl.sed[j].astype(float))
        other = dVc-cont
        assert np.all(other >= -1e-12*dVc), other.min()
        other = np.maximum(other,0.)
        separate = super()._spread_collision(cont)+super()._spread_collision(other)
        self.tiny.update(separate_change=abs(separate-baseline).sum()/2e9)
        self.results += metrics(self,dict(separate=separate),d,'earth')
        self.erosion_totals.clear()
        self.erosion_totals.update(before)
        self.diagnostic['arrival'] = dVc/self.g.area
        return baseline


def check(age):
    sim,h = forced.resume(ROOT,age,CACHE)
    assert digest(sim.state())==reference()[str(age)]
    instrument(sim,Sensitivity)
    h,info = forced.drive(sim,h,ROOT/'stages',age)
    assert digest(sim.state())==reference()[str(age-1)]
    save(OUT/f'sensitivity-{age}.csv',[sim.tiny])
    save(OUT/f'kernel-{age}.csv',sim.results)
    print(sim.tiny,flush=True)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('age',type=int)
    p.add_argument('--until',type=int,default=0)
    p.add_argument('--check',action='store_true')
    args = p.parse_args()
    if args.check:
        check(args.age)
    else:
        simulate(f'additive-{args.age}',args.age,args.until,observer=Ring,belt=True,
                 keep=(20,15,10,5),collect_maps=True)
