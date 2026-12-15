"""Find the material in a prescribed pre-erosion peak and measure it on either side of erosion."""
from argparse import ArgumentParser
import copy
import json
import numpy as np
from planet_grid.fields import nearest_nodes
from planet_tectonics.graphops import nearest_label

from scripts.earth_windows import ROOT,OUT,CACHE,forced,water,reference,digest
from scripts.earth_window_read import Steps,instrument
from scripts.earth_event_atlas import coords,save
from spread import by_mass


def plates(s):
    # Retain only material arrays, not a second copy of the whole planet.
    return {p.id:(p.mask.copy(),p.thick.copy(),p.sed.copy(),p.under.copy()) for p in s.plates}


class Height(Steps):
    def _merge_shares(self,small,k,j,free,big):
        shares,chosen = super()._merge_shares(small,k,j,free,big)
        g = self.g
        area = g.area
        part = np.bincount(j,weights=area[k],minlength=g.size)
        active = (part>0)&small.cont
        if not active.any():
            return shares,chosen
        own = self.owner[self._forward_nodes(small)]==small.id
        extra = small.mask&small.cont&own&(part==0)
        represented = np.flatnonzero(active|extra)
        source = represented.copy()
        if extra.any():
            lab = np.where(active,np.arange(g.size),-1).astype(np.int64)
            near,_ = nearest_label(lab,g.nbr,g.dist)
            source[extra[represented]] = near[represented[extra[represented]]]
        volume = small.thick[represented].astype(float)*area[represented]
        totals = np.bincount(source,weights=volume,minlength=g.size)
        np.testing.assert_allclose(totals[active],shares['thick'][active]*part[active],rtol=1.e-10)
        for arg in np.flatnonzero(small.cont[j]):
            dst,src = int(k[arg]),int(j[arg])
            self.incoming.append(dict(age=int(-self.t-1),plate=big.id,site=dst,src_grid=small.id,
               representative=src,thickness=shares['thick'][src],dest_km2=area[dst]/1e6,
               original=big.thick[dst] if big.mask[dst] else 0.,area_read=part[src]/1e6,
               before_cont=bool(big.mask[dst]&big.cont[dst]),replaces=bool(chosen[arg]),mode='exposed'))
        for r,src in zip(represented,source):
            self.origins.append(dict(age=int(-self.t-1),grid=small.id,site=r,representative=src,
                area=area[r]/1e6,thickness=small.thick[r],sed=small.sed[r],
                world=self._forward_nodes(small)[r],owned=own[r],under=small.under[r]))
        return shares,chosen

    def _carry_columns(self,small,P,js):
        g = self.g
        kp = nearest_nodes(g,(g.xyz[js]@small.Q.T)@P.Q)
        for b,i in zip(js,kp):
            self.incoming.append(dict(age=int(-self.t-1),plate=P.id,site=i,src_grid=small.id,
                representative=b,thickness=small.thick[b]*g.area[b]/g.area[i],dest_km2=g.area[i]/1e6,
                original=P.thick[i] if P.mask[i] else 0.,area_read=g.area[i]/1e6,
                before_cont=bool(P.mask[i]&P.cont[i]),replaces=not(P.mask[i]&P.cont[i]),mode='carried'))
            self.origins.append(dict(age=int(-self.t-1),grid=small.id,site=b,representative=b,
                area=g.area[b]/1e6,thickness=small.thick[b],sed=small.sed[b],
                world=self._forward_nodes(small)[b],owned=False,under=small.under[b]))
        return super()._carry_columns(small,P,js)

    def _rift(self):
        self.initial = self.world['thick'].copy()
        self.c0 = self.world['cont'].copy()
        self.cover = self.world['sed'].copy()
        self.ids = [p.id for p in self.plates]
        self.reader = self._claim_idx[self.owner_slot,np.arange(self.g.size)]
        # Keep material as of the *read*, before reassignment to the next step.
        self.assembled = plates(self)
        return super()._rift()

    def _subduction_thickening(self,th):
        sub = super()._subduction_thickening(th)
        self.diagnostic['sub'] = sub.copy()
        return sub

    def _spread_collision(self,volume):
        if self.method=='ring':
            self.diagnostic['arrival'] = volume/self.g.area
            spread = by_mass(self,volume)
            np.testing.assert_allclose(spread.sum(),volume.sum(),rtol=1.e-7)
            return spread
        return super()._spread_collision(volume)

    def _erosion_substep(self,i,thick,y,base,z):
        # Retain the height the erosion calculation actually used.
        if i==0:
            self.cuts = []
        self.cuts.append(z.copy())

    def _erode(self,th):
        # Reconstruct each site's read of the previous collision credit, with
        # the same overlap weights used by the normal material composition.
        self.inherited = np.zeros(self.g.size)
        self.by_area = np.zeros(self.g.size)
        self.moved = {}
        for old,new in self.moves:
            self.moved.update(zip(new,old))
        for k,pl in enumerate(self.plates):
            ws,cs,wt = self._tent[k]
            if not len(ws):
                continue
            pc = self.prev_credit.get(pl.id,np.zeros(self.g.size))
            g = self.g
            credit = pc.copy()
            ratio = np.zeros(g.size)
            for old,new in self.moves:
                if new.size and new[0]//g.size==pl.id:
                    src = old[0]//g.size
                    u,v = old%g.size,new%g.size
                    if src not in self.previous:
                        continue
                    scale = g.area[u]/g.area[v]
                    prior = self.previous[src][1][u]
                    ratio[v] = pl.thick[v]-prior
                    credit[v] = self.prev_credit.get(src,np.zeros(g.size))[u]*scale
            self.inherited[ws] = (credit[cs]*wt).sum(1)
            self.by_area[ws] = (ratio[cs]*wt).sum(1)
        self.cases = {}
        if int(-self.t) in self.test_ages:
            orig = self.surface(th)
            self.cases['check'],self.bulk,base = orig
            self.cases['no_cover'] = self.surface(th,np.zeros_like(th))[0]
            # Diagnostic reads remove positive increments on actual columns.
            # Hold physics and water fixed, solve sea independently each time.
            for name,x in [('previous',self.inherited),('rescale',self.by_area),
                           ('subduction',self.diagnostic['sub']),('recent',th-self.initial)]:
                amount = np.minimum(np.maximum(x,0.),th)
                self.cases[name] = self.surface(th-amount)[0]
        else:
            self.bulk = np.full(self.g.size,np.nan)
        q = super()._erode(th)
        if self.cases:
            np.testing.assert_array_equal(self.cases['check'],self.z_last)
            np.testing.assert_allclose(self.sea_level,base,atol=1.e-7)
        return q

    def _update_rasters(self,*args,**kwargs):
        super()._update_rasters(*args,**kwargs)
        credit = self.diagnostic['stack']*self.g.area
        self.curr_credit = {}
        for k,key in enumerate(self.ids):
            ws = self._tent[k][0]
            self.curr_credit[key] = np.bincount(self.reader[ws],weights=credit[ws],
                                               minlength=self.g.size)/self.g.area


def columns(s,i):
    k = s.owner_slot[i]
    pid = s.ids[k]
    ws,cs,wt = s._tent[k]
    if s.new_crust[i]:
        return
    n = s.g.size
    pos = np.searchsorted(ws,i)
    assert ws[pos]==i
    m,j = np.unique(cs[pos],return_inverse=True)
    a = np.bincount(j,weights=wt[pos])
    snapshot = s.assembled[pid]
    np.testing.assert_allclose(a@snapshot[1][m],s.initial[i],atol=1.e-7)
    for site,weight in zip(m,a):
        if weight<=0:
            continue
        key = pid*n+site
        prior = s.moved.get(key,key)
        old,b = divmod(prior,n)
        live = old in s.previous and s.previous[old][0][b]
        def earlier(index):
            return s.previous[old][index][b] if live else np.nan
        yield dict(age=int(-s.t),node=i,plate=pid,site=site,weight=weight,area=s.g.area[site]/1e6,
                   thick=snapshot[1][site],sed=snapshot[2][site],under=snapshot[3][site],
                   old=old,index=b,old_area=s.g.area[b]/1e6,old_thick=earlier(1),old_sed=earlier(2),
                   old_under=earlier(3),credit=s.prev_credit[old][b] if old in s.prev_credit else np.nan)


def read(s,rows,sources,focus,region):
    t = int(-s.t)
    d = s.diagnostic
    z = s._surface[1]
    pre = d['pre']
    top = int(pre.argmax())
    end = int(z.argmax())
    x,y = s.x,s.y
    for i in np.unique([*focus,top,end,*np.flatnonzero(z>8850.),
                        int(np.where(region,pre,-np.inf).argmax()),int(np.where(region,z,-np.inf).argmax())]):
        row = dict(age=t,node=i,top=i==top,end=i==end,lon=x[i],lat=y[i],owner=s.owner[i],
                   cont=s.c0[i],gap=s.new_crust[i],raw=s.initial[i],solid=s.cover[i],bulk=s.bulk[i],
                   prior_gain=s.inherited[i],rescale=s.by_area[i],pre=pre[i],post=z[i],
                   presea=d['presea'],sea=s.sea_level,final=s.world['thick'][i],
                   final_sed=s.world['sed'][i],dynamic=s.dyn[i])
        row.update({key:d[key][i] for key in ('gather','flow','rift','sub','deformed','cut','deposit','arrival','stack')})
        row.update({f'erode_{k}':u[i] for k,u in enumerate(s.cuts)})
        row.update({key:s.cases[key][i] if s.cases else np.nan
                    for key in ('no_cover','previous','subduction','recent')})
        row['rescale_read'] = s.cases['rescale'][i] if s.cases else np.nan
        rows.append(row)
        sources.extend(columns(s,i))
    return top,end


def run(case,start,end,ages,mode,focus,retire):
    folder = CACHE if case=='control' else OUT/case/'spike'
    ref = reference() if case=='control' else json.loads((folder/'hashes.json').read_text())
    s,h = forced.resume(ROOT,start,folder)
    assert digest(s.state())==ref[str(start)]
    s.method = mode
    s.incoming,s.origins = [],[]
    s.test_ages = ages
    s.prev_credit = {}
    s.x,s.y = coords(s.g.xyz)
    region = (s.x>=73)&(s.x<96)&(s.y>=26)&(s.y<36)
    rows,sources,logs = [],[],[]
    out = OUT/f'peak-{case}-{start}-{mode}'
    out.mkdir(exist_ok=True)
    for u in range(start,end,-1):
        s.previous = plates(s)
        instrument(s,Height)
        if mode=='grid':
            s.separate_grids = (u-1) in retire
            s.follow_material = True
        h,info = forced.drive(s,h,ROOT/'stages',u)
        st = s.state()
        if mode in ('control','trace') or (mode=='grid' and u-1>max(retire)):
            assert digest(st)==ref[str(u-1)]
        water(s)
        top,last = read(s,rows,sources,focus,region)
        if u-1 in ages:
            np.savez_compressed(out/f'{u-1:03}.npz',elevation_m=st['elevation_m'],
                                continental=st['continental'],sea=s.sea_level)
        cut = -s.diagnostic['cut']
        logs.append(dict(**forced.monitor(s,st),**info,sea=s.sea_level,water=water(s),
                         pre=int(top),prepeak=float(s.z_last[top]),post=int(last),
                         erosion=float(cut@s.g.area/1e9),maxcut=float(cut.max()),
                         buried=sum(float(s.g.area[p.mask&(p.under>0)].sum()/1.e12) for p in s.plates),
                         highland=float(s.g.area[region&(s._surface[1]>=4000)].sum()/1.e12)))
        print(case,u-1,mode,top,last,round(s.z_last[top]),round(s._surface[1][last]),flush=True)
        s.prev_credit = s.curr_credit
        save(out/'events.csv',rows)
        save(out/'sources.csv',sources)
        (out/'peaks.json').write_text(json.dumps(logs))
    if s.incoming:
        save(out/'incoming.csv',s.incoming)
        save(out/'origins.csv',s.origins)


if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('case')
    p.add_argument('start',type=int)
    p.add_argument('end',type=int)
    p.add_argument('--ages',type=int,nargs='+',required=True)
    p.add_argument('--focus',type=int,nargs='*',default=[])
    p.add_argument('--retire',type=int,nargs='*',default=[])
    p.add_argument('--modes',choices=['control','ring','grid','trace'],nargs='+',default=['control'])
    args = p.parse_args()
    for mode in args.modes:
        run(args.case,args.start,args.end,args.ages,mode,args.focus,args.retire)
