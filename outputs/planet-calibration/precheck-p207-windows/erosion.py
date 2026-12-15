"""Isolate intra-step erosion, water and flexure on exact prescribed departures."""
import argparse
import copy
import json

import numpy as np

from planet_landscape.graph_landscape import priority_flood
from planet_tectonics.lithosphere import elevation_term,submerged_increment
from scripts.earth_window_read import Steps, instrument, read_earth_at
from scripts.earth_event_atlas import boxes,coords,low,references,save,marine_surface,main_water,largest
from scripts.earth_windows import ROOT,OUT,CACHE,forced,reference,digest,water
from scripts.earth_event_replay import OUT as LEGACY,ROOT as OLD


class Refresh(Steps):
    def _erosion_substep(self,i,thick,y,base,z):
        if i==0:
            self.reads = []
            self.level = self.sea_level
        mirror = copy.copy(self)
        mirror.sea_level = self.level
        if i==0:
            self.reads.append(dict(i=i,sea=self.sea_level,peak=z.max(),cut=0.,deposit=0.))
            return
        cut = np.minimum(y,0.)
        sed = np.maximum(y,0.)
        # Use the same lagged loading level as the subsequent commit
        # unless a branch specifically advances the loading iterate.
        e,sh,sea = mirror.surface(thick+cut,sed)
        a = self.g.area/1e9
        self.reads.append(dict(i=i,sea=sea,peak=e.max(),cut=a@cut,deposit=a@(sed-self.world['sed'])))
        if self.refresh=='advance':
            self.level = sea
        if self.refresh!='hold':
            # Keep the same signed y. If y is negative, the model tracks
            # crust cut rather than a positive sediment column.
            return e-np.where(y>0,sh,y)


def mask(g,p,name):
    j = p['modern']
    return boxes(*coords(g.xyz[j]))[name]&low(references(g)[j])


def pool(g,p,m,t,z0,z1):
    j,h = p['world'][[t,t-1]]
    m = m&(p['key'][t]>=0)
    new = ~main_water(z0,g)[j]&main_water(z1,g)[h]
    for test in (new&(z0[j]<=0),new,~main_water(z0,g)[j]&(z0[j]<=0),m):
        if (m&test).any():
            return np.flatnonzero(m&test)[np.argmin(z0[j[m&test]])]


def measure(g,p,q,node,t,label,z,sea):
    w = p['world'][t]
    n = w[node]
    i = p['modern']
    a = g.area[i]/1e12
    ocean = main_water(z,g)
    spill = priority_flood(z, ocean&(z < -1500.), np.zeros(g.size,bool),g.nbr,0.)
    gate = np.flatnonzero(z==spill[n])[0]
    x,y = coords(g.xyz[[gate]])
    marine = marine_surface(z,g)[0]
    partial = np.zeros(g.size,bool)
    partial[i[q&low(marine[w])]] = True
    return dict(age=t,label=label,sea=sea,node=n,pool=z[n],gate=gate,lon=x[0],lat=y[0],sill=z[gate],
                datum=z[gate]+sea,raw=a[q&(z[w]<=0)].sum(),main=a[q&ocean[w]].sum(),
                marine=a[q&(marine[w]<=0)].sum(),patch=largest(g,g.area/1e12,partial))


def surfaces(sim,near):
    frozen = copy.copy(sim)
    frozen.sea_level = sim.loading_sea_level
    w,d = sim.world,sim.diagnostic
    def read(remove):
        thick = w['thick']-remove*d['cut']
        sed = w['sed']-remove*d['deposit']
        u,b,h = frozen.surface(thick,sed)
        return dict(z=u,bulk=b,sea=h,thick=thick,solid=sed)
    result = {k:read(sel) for k,sel in [('final',False),('undo_all',True),('undo_near',near),('undo_far',~near)]}
    np.testing.assert_array_equal(result['final']['z'],sim._surface[1])
    np.testing.assert_allclose(result['final']['sea'],sim.sea_level,rtol=0,atol=1.e-7)
    return result,read


def displacement(sim,before,after):
    """Exact secant integration of the two solved, volume-conserving baths."""
    p,w,g = sim.p,sim.world,sim.g
    c = w['cont']
    u,v = before['z'],after['z']
    weight = np.divide(np.minimum(v,0.)-np.minimum(u,0.),v-u,out=(v<0).astype(float),where=v!=u)
    wet = g.area*weight
    wet /= wet.sum()
    dl = np.where(c,elevation_term(sim.t-w['therm'],p),0.)
    k = p['rho_water']/(p['rho_mantle']-p['rho_water'])
    def decompose(s):
        bed = s['z']+s['sea']
        thermal = -submerged_increment(bed-sim.loading_sea_level,-dl,p)
        thin = np.where(c,np.minimum(s['thick']-p['cont_ref_thick_m'],0.),0.)
        bare = p['cont_ref_elev_m']+(1.-p['rho_crust']/p['rho_mantle'])*thin
        local = bare+k*np.minimum(bare-sim.loading_sea_level,0.)-thin
        solid,bulk = s['solid'],s['bulk']
        return dict(crystalline=s['thick'],local=local,solid=solid,pores=bulk-solid,
                    bending=bed-thermal-local-s['thick']-bulk,thermal=thermal)
    a,b = map(decompose,(before,after))
    shift = {k:(b[k]-a[k]) for k in a}
    np.testing.assert_allclose(sum(shift.values()),v+after['sea']-u-before['sea'],atol=1.e-6)
    np.testing.assert_allclose(wet@sum(shift.values()),after['sea']-before['sea'],atol=.01,rtol=0.)
    return wet,shift


def districts(g,c):
    x,y = coords(g.xyz)
    zones = np.full(g.size,'other_land',dtype='U20')
    zones[~c] = 'Atlantic_sector'
    zones[~c&(x>=20)&(x<120)] = 'Indian_sector'
    zones[~c&((x>=120)|(x< -100))] = 'Pacific_sector'
    zones[~c&(abs(y)>60)] = 'polar_water'
    zones[c&(x>=-90)&(x< -60)&(y>=-55)&(y<12)] = 'Andes_sector'
    zones[c&(x>=-170)&(x< -45)&(y>=12)] = 'North_America'
    zones[c&(x>=-10)&(x<70)&(y>=25)&(y<55)] = 'west_Eurasia'
    zones[c&(x>=70)&(x<100)&(y>=20)&(y<45)] = 'India_Tibet'
    zones[c&(x>=95)&(x<170)&(y>=-15)&(y<20)] = 'SE_Asia'
    zones[c&(x>=100)&(x<170)&(y>=20)&(y<60)] = 'east_Asia'
    return zones


def budget(sim,near,solves,read,folder):
    """Classify effects at receivers and separately switch the net sources on in both orders."""
    g,w,d = sim.g,sim.world,sim.diagnostic
    a = g.area/1e9
    zones = districts(g,w['cont'])
    regions = sorted(set(zones))
    signs = np.where(d['cut']+d['deposit']<0,'loss','gain')
    rows = []
    for name in ('undo_all','undo_far','undo_near'):
        wet,shift = displacement(sim,solves[name],solves['final'])
        total = sum(shift.values())
        for k in regions+['all']:
            for sign in ('loss','gain','net'):
                m = ((zones==k)|(k=='all'))&((signs==sign)|(sign=='net'))
                rows.append(dict(start=name,region=k,change=sign,area=a[m].sum()/1e3,
                                 **{key:wet[m]@v[m] for key,v in shift.items()},total=wet[m]@total[m]))
    save(folder/'water.csv',rows)
    source = []
    groups = [(zone,sign) for zone in regions for sign in ('gain','loss')]
    for order,seq in [('forward',groups),('reverse',groups[::-1])]:
        off = ~near
        prev = solves['undo_far']['sea']
        for zone,sign in seq:
            m = (zones==zone)&(signs==sign)&~near
            off = off&~m
            new = read(off)['sea']
            source.append(dict(order=order,region=zone,sign=sign,sea_change=new-prev,
                               cut_km3=a[m]@d['cut'][m],sed_km3=a[m]@d['deposit'][m]))
            prev = new
        np.testing.assert_allclose(prev,sim.sea_level,atol=1e-6,rtol=0.)
    save(folder/'sources.csv',source)
    wet,shift = displacement(sim,solves['undo_far'],solves['final'])
    np.savez_compressed(folder/'remote.npz',effect=(wet*sum(shift.values())).astype('f4'),
                        solid=(d['cut']+d['deposit']).astype('f4'),mask=w['cont'])


def replay(history,t,region,options,*,account=True,tag='',anchor=None):
    old = history==198
    root,cache,paths = (OLD,LEGACY/'51',LEGACY) if old else (ROOT,CACHE,OUT)
    folder = OUT/f'erosion-{history}-{region}-{t}{tag}'
    folder.mkdir(exist_ok=False)
    with np.load(paths/'paths.npz') as data:
        p = {k:data[k] for k in ('world','modern','key')}
    def load():
        return forced.resume(root,t,cache)
    def check(s,h,st):
        checks[-int(s.t)] = digest(st)
    checks = {}
    forced.verify(root,'forced',t,t-1,observe=check,restart_folder=cache)
    if not old:
        for age,code in checks.items():
            assert reference()[str(age)]==code
    rows,ledger,steps = [],[],[]
    for n,kind in [(4,'control')]+options:
        sim,hosts = load()
        g = sim.g
        label = f'{kind}-{n}'
        assert digest(sim.state())==checks[t]
        prev,prev_sea = sim._surface[1].copy(),sim.sea_level
        sim.p['erosion_substeps'] = n
        instrument(sim,Refresh)
        sim.refresh = kind if kind!='control' else 'hold'
        hosts,info = forced.drive(sim,hosts,root/'stages',t)
        water(sim)
        d = sim.diagnostic
        z = sim._surface[1]
        if kind=='control':
            assert digest(sim.state())==checks[t-1]
            m = mask(g,p,region)
            q = m&(p['key'][t]>=0)
            node = pool(g,p,m,t,prev,z) if anchor is None else anchor
            assert q[node]
            rows.append(measure(g,p,q,node,t,'before',prev,prev_sea))
            rows.append(measure(g,p,q,node,t-1,'pre_erosion',d['pre'],d['presea']))
            final = measure(g,p,q,node,t-1,label,z,sim.sea_level)
            k = final['gate']
            near = g.xyz@g.xyz[k]>=np.cos(300e3/g.radius)
            solves,read = surfaces(sim,near)
            for name,s in solves.items():
                rows.append(measure(g,p,q,node,t-1,name,s['z'],s['sea']))
            if account:
                budget(sim,near,solves,read,folder)
            np.savez_compressed(folder/'maps.npz',before=prev.astype('f4'),pre=d['pre'].astype('f4'),
                                z=z.astype('f4'),reverse=solves['undo_far']['z'].astype('f4'),
                                cut=d['cut'].astype('f4'),sed=d['deposit'].astype('f4'))
            del solves,read
            check_pre = d['pre']
        np.testing.assert_array_equal(d['pre'],check_pre)
        row = measure(g,p,q,node,t-1,label,z,sim.sea_level)
        rows.append(row)
        a = g.area/1e9
        residual = a@(d['deposit']+d['cut'])
        ledger.append(dict(label=label,sea=sim.sea_level,pre_sea=d['presea'],site=k,z=z[k],bed=z[k]+sim.sea_level,
                           peak=z.max(),minimum=sim.state()['crust_thickness_m'].min(),cut=a@d['cut'],
                           cover=a@d['deposit'],residual=residual,rock=a@sim.world['rock']))
        steps.extend([dict(label=label,**r) for r in sim.reads])
        print(folder.name,label,'sill/main/sea/peak/balance',*[round(v,3) for v in
              (row['sill'],row['main'],row['sea'],z.max(),residual)],flush=True)
        del sim,hosts
    save(folder/'gates.csv',rows)
    save(folder/'ledger.csv',ledger)
    save(folder/'steps.csv',steps)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('history',type=int,choices=(198,206))
    p.add_argument('age',type=int)
    p.add_argument('region',default='Amazon',nargs='?')
    p.add_argument('--tag',default='')
    p.add_argument('--anchor',type=int)
    p.add_argument('--counts',type=int,nargs='+',default=[4,8,16])
    p.add_argument('--no-budget',action='store_true')
    args = p.parse_args()
    options = [(i,k) for i in args.counts for k in ('hold','refresh','advance') if (i,k)!=(4,'hold')]
    replay(args.history,args.age,args.region,options,account=not args.no_budget,tag=args.tag,anchor=args.anchor)
