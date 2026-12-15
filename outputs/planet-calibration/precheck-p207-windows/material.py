"""Step-closed ledgers on the distinct moving sites feeding present-day land."""
import argparse

import numpy as np
from scripts.earth_window_read import Regions,Steps,instrument
from scripts.earth_windows import (ROOT,OUT,advance,forced,digest,water,reference)
from scripts.earth_window_branch import departure
from scripts.earth_event_atlas import save


def read(sim,key):
    a = {k:np.zeros(len(key),float) for k in ['thick','sed','under','cont','therm','present']}
    n = sim.g.size
    for p in sim.plates:
        q = np.flatnonzero((key//n)==p.id)
        j = key[q]%n
        for k,arr in a.items():
            arr[q] = getattr(p, 'mask' if k=='present' else k)[j]
    return a


class Return(Steps):
    def step(self):
        self.beginning = read(self,self.current)
        super().step()

    def _tent_return(self,k,pl,wn,d,name,geometry):
        result = super()._tent_return(k,pl,wn,d,name,geometry)
        if name not in ('thick','sed') or pl.id not in self.selection:
            return result
        ix,js = self.selection[pl.id]
        sites,delta = result
        loc = np.searchsorted(sites,js)
        ok = loc<len(sites)
        ok[ok] &= sites[loc[ok]]==js[ok]
        ix,loc = ix[ok],loc[ok]
        self.change[name][ix] = delta[loc]
        if name=='thick':
            # Same incoming stock for each of the diagnostic return reads.
            cut = self.diagnostic['cut']
            book = self.erosion_totals
            self.erosion_totals = {}
            try:
                have,a = super()._tent_return(k,pl,wn,cut,name,geometry)
                other,b = super()._tent_return(k,pl,wn,d-cut,name,geometry)
            finally:
                self.erosion_totals = book
            assert np.array_equal(have,sites) and np.array_equal(other,sites)
            self.change['erosion'][ix] = .5*(a[loc]+delta[loc]-b[loc])
            self.change['erosion_first'][ix] = a[loc]
        return result

    def _update_rasters(self,*args,**kwargs):
        self.change = {k:np.zeros(len(self.current)) for k in
                       ('collision','thick','erosion','erosion_first','sed')}
        super()._update_rasters(*args,**kwargs)
        paid = self.diagnostic['stack']*self.g.area
        total = 0.
        for k,pl in enumerate(self.plates):
            ws = self._tent[k][0]
            total += paid[ws].sum()
            if pl.id not in self.selection:
                continue
            take,j = self.selection[pl.id]
            vol = np.bincount(self._claim_idx[k,ws],weights=paid[ws],minlength=self.g.size)
            self.change['collision'][take] = vol[j]/self.g.area[j]
        np.testing.assert_allclose(total,paid[~self.new_crust].sum(),rtol=1.e-9,atol=1.)


def parts(s,reg,t,old,previous):
    current = s.current
    before = s.beginning
    now = read(s,current)
    f = s.change
    n = s.g.size
    assert np.all((current<0)|(now['present']>0))
    full = reg.paths['key'][250]>=0
    both = (current>=0)&(old>=0)
    assert (before['present'][both]>0).all()
    assert (previous['present'][both]>0).all()
    a0,a1 = s.g.area[old%n]/1e12,s.g.area[current%n]/1e12
    H,S = (previous[k] for k in ('thick','sed'))
    h,d = (before[k] for k in ('thick','sed'))
    u,v = (now[k] for k in ('thick','sed'))
    e = f['erosion']
    c,r = f['collision'],f['thick']
    q = f['sed']
    extra_h = u-h-c-r
    extra_s = v-d-q
    moved = (old!=current)&both
    # Strictly a gross change at the material site. The world cut can
    # have opposite signs at neighbouring readers of that same site.
    fields = dict(initial=H,initial_sed=S,assigned=h-H,assigned_sed=d-S,crust=u,solid=v,
             collision=c,erosion=e,other=r-e,first=f['erosion_first'],extra_h=extra_h,
             deposit=np.maximum(q,0),removed=np.minimum(q,0),extra_s=extra_s,
             continental=now['cont'],under=(now['under']>0),moved=moved,
             surface=s._surface[1][reg.paths['world'][t]])
    np.testing.assert_allclose((H+fields['assigned']+c+e+fields['other']+extra_h)[both],u[both],atol=.0001)
    np.testing.assert_allclose((S+fields['assigned_sed']+q+extra_s)[both],v[both],atol=.0001)
    for region,mask in reg.masks.items():
        for label,sample in [('fixed',full&mask),('common',both&mask)]:
            if not sample.any():
                continue
            area=reg.a[sample]
            mean = {k:area@x[sample]/area.sum() for k,x in fields.items()}
            # One area and volume per distinct plate node, even when
            # several reference sites read the column today.
            all_sites = np.flatnonzero(sample)
            b = all_sites[np.unique(current[all_sites],return_index=True)[1]]
            assert len(np.unique(old[all_sites]))==len(b)
            p0,p1 = a0[b],a1[b]
            vols = {k:1e3*(p1@fields[k][b]) for k in
                    ('collision','erosion','other','extra_h','deposit','removed','extra_s')}
            vols.update(assigned=1e3*(p1@h[b]-p0@H[b]),assigned_sed=1e3*(p1@d[b]-p0@S[b]),
                        delta=1e3*(p1@u[b]-p0@H[b]),delta_sed=1e3*(p1@v[b]-p0@S[b]))
            np.testing.assert_allclose(vols['delta'],sum(vols[k] for k in
                  ('assigned','collision','erosion','other','extra_h')),rtol=1.e-9,atol=.0001)
            np.testing.assert_allclose(vols['delta_sed'],sum(vols[k] for k in
                  ('assigned_sed','deposit','removed','extra_s')),rtol=1.e-9,atol=.0001)
            yield dict(age=t,region=region,sample=label,area=area.sum(),sites=len(b),
                       before=p0.sum(),after=p1.sum(),**mean,**{'km3_'+k:x for k,x in vols.items()})


def run(start,end):
    s,h,short = departure(start)
    assert s.p['remap_rule']=='overlap'
    reg = Regions(s.g)
    signatures=reference()
    out=OUT/f'ledger-{start}'
    out.mkdir(exist_ok=True)
    data,signals = [],[]
    def record():
        fl = s.mantle.flow
        signals.append(dict(age=int(-s.t),**{f'l{i}':v for i,v in enumerate(fl.raw_power)},
                            placed=(fl.raw_power@fl.scale**2/4/np.pi)**.5,
                            mass=fl.record.total_mass()))
    record()
    for u in range(start,end,-1):
        path = reg.paths['key']
        instrument(s,Return)
        old,current = path[u],path[u-1]
        prev = read(s,old)
        s.current = current
        s.selection = {}
        for k in np.unique(current[current>=0]//s.g.size):
            q = np.flatnonzero(current//s.g.size==k)
            s.selection[k] = q,current[q]%s.g.size
        h,info = advance(s,h,short,u)
        assert digest(s.state())==signatures[str(u-1)]
        water(s)
        record()
        data.extend(parts(s,reg,u-1,old,prev))
        if (u-1)%10==0 or (u-1)==end or u==start:
            print(u-1,'verified',round(s.sea_level,2),flush=True)
            save(out/'budget.csv',data)
            save(out/'flow.csv',signals)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('start',type=int)
    p.add_argument('end',type=int)
    a = p.parse_args()
    run(a.start,a.end)
