"""Trace and measure prescribed Earth material at regional scale.

python -m scripts.earth_window_read paths
python -m scripts.earth_window_read control
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json

import numpy as np

from planet_grid.fields import nearest_nodes, equirect_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_landscape.graph_landscape import priority_flood
from planet_reviews.geography import marine_surface
from planet_tectonics.lithosphere import elevation_term, submerged_increment
from scripts.earth_drift import AGES
from scripts.earth_history import read_earth
from scripts.earth_event_atlas import boxes, coords, largest, low, main_water, references, save
from scripts.earth_event_basins import subregions
from scripts.earth_event_paths import find, previous
from scripts.earth_event_ranges import LONGITUDES, profile
from scripts.earth_window_belt import Belt
from scripts.earth_windows import (ROOT, CACHE, OUT, Driven, forced, reference,
                                   start, advance, check_frame, control, digest, water)


def trace():
    reference()
    g = CubeSphere(217)
    x, y = coords(g.xyz)
    area = np.logical_or.reduce(list(boxes(x,y).values()))
    area |= (x>=73) & (x<96) & (y>=23) & (y<40)
    modern = np.flatnonzero(area & (references(g)>0))
    results = []
    for t in range(251):
        with np.load(CACHE/f'address-{t:03}.npz') as data:
            if t == 0:
                key = data['reader'][modern]
            live = np.cumsum(data['live'])
            match = find(live, key)[1] & (key >= 0)
            key[~match] = -1
            slot = np.searchsorted(data['ids'], key//g.size)
            loc = modern.copy()
            if t:
                v = np.einsum('ijk,ik->ij', data['Q'][slot[match]], g.xyz[key[match] % g.size])
                loc[match] = nearest_nodes(g, v)
            before = key.copy()
            if t < 250:
                before[~find(np.cumsum(data['entered']), key)[1]] = -1
                before = previous(before, data['moves'])
            # If a weld or a refill has no unique incoming cell, stop here.
            results.append(dict(key=key.copy(), world=loc.astype('i4'),
                                host=np.where(match,data['host'][slot],-1).astype('i4'),
                                hidden=np.isin(key, data['buried']), moved=(key != before)&(before>=0)))
            key = before
    np.savez_compressed(OUT/'paths.npz', modern=modern, **{k:np.stack([r[k] for r in results]) for k in results[0]})


def field_terms(sim, state):
    """Invert the actual lagged thermal increment and split the dynamic term."""
    p = sim.p
    if p['thermal_water_rule'] != 'below':
        raise ValueError('Wrong water rule for this decomposition')
    m = sim.mantle
    z = sim._surface[1]
    bed = z+sim.sea_level
    c = sim.world['cont']
    dl = np.where(c, elevation_term(sim.t-sim.world['therm'],p),0.)
    dyn = sim._mantle_displacement(z,sim.sea_level,sim.loading_sea_level)
    base_z = bed-sim.loading_sea_level
    if sim._continuous_mantle():
        base_z = base_z-dyn
    thermal = -submerged_increment(base_z,-dl,p)
    swells = m.swells(sim.t)
    f = np.clip((sim.t-m.t0)/p['dt_knot_myr'],0.,1.)
    angle = .5*np.pi*f*f*(3.-2.*f)
    placed = np.sin(angle)*m.flow.h_air
    random = m.air(sim.t)-placed
    thick = sim.world['thick']
    d = thick-p['cont_ref_thick_m']
    rm = p['rho_mantle']
    base = p['cont_ref_elev_m']+np.minimum(d,0.)*(rm-p['rho_crust'])/rm
    base += np.minimum(base-sim.loading_sea_level,0.)*p['rho_water']/(rm-p['rho_water'])
    load = np.maximum(d,0.)
    bulk = sim._surface[2]
    residual = bed-thermal-dyn-base-load-bulk
    # This split of basement and flexure applies only to continental columns.
    return dict(z=z, bed=bed, thermal=thermal, dynamic=dyn, random=random, placed=placed,
                swell=swells, wet_gain=dyn-placed-random-swells, crust=thick,
                solid=sim.world['sed'], bulk=bulk, cont=c, new=state['new_crust'],
                base=np.where(c,base,0.), load=np.where(c,load,0.),
                bend=np.where(c,residual,0.), ocean=np.where(c,0.,residual+base+load))


class Steps(Driven):
    def _on_host_move(self, src, old, dst, new):
        n = self.g.size
        self.moves.append(np.stack([src.id*n+old,dst.id*n+new]))

    def _rift(self):
        w = self.world
        self.diagnostic = dict(gather=w['thick'].copy(), initial_sed=w['sed'].copy())
        delta = super()._rift()
        self.diagnostic['rift'] = delta.copy()
        return delta

    def _funded_flow(self, before, rift, dt):
        th, unpaid = super()._funded_flow(before,rift,dt)
        self.diagnostic['gather'] = before
        self.diagnostic['flow'] = th+unpaid-before-rift
        return th, unpaid

    def _erode(self, thick):
        d = self.diagnostic
        d['deformed'] = thick.copy()
        d['initial_cont'] = self.world['cont'].copy()
        d['preload'] = self.sea_level
        cut, deposit = super()._erode(thick)
        d.update(cut=cut, deposit=deposit, pre=self.z_last, presea=self.sea_level)
        return cut, deposit

    def _spread_collision(self, dVc):
        self.diagnostic['arrival'] = dVc/self.g.area
        spread = super()._spread_collision(dVc)
        np.testing.assert_allclose(spread.sum(),dVc.sum(),rtol=1e-7)
        return spread

    def _update_rasters(self, *args, **kwargs):
        before = self.tectonic
        super()._update_rasters(*args, **kwargs)
        self.diagnostic['stack'] = self.tectonic-before
        self.diagnostic.setdefault('arrival',self.diagnostic['stack'])


def read_earth_at(x, y, t):
    return read_earth(t)[(90-y).astype(int).clip(0,179),(180+x).astype(int)%360]


def bed_fields(sim, st):
    f = field_terms(sim,st)
    d = getattr(sim,'diagnostic',None)
    w = f['z']
    if d is not None:
        for name in ('pre','gather','initial_sed','flow','rift','deformed','cut','deposit','stack'):
            f[name] = d[name]
        f['prebed'] = d['pre']+d['presea']
    else:
        for name in ('pre','gather','initial_sed','flow','rift','deformed','cut','deposit','stack','prebed'):
            f[name] = np.full_like(w,np.nan)
    return f


class Regions:
    def __init__(self, g):
        self.g = g
        with np.load(OUT/'paths.npz') as data:
            self.paths = dict(data)
        i = self.paths['modern']
        self.x,self.y = coords(g.xyz)
        self.a = g.area[i]/1e12
        self.ref = references(g)[i]
        self.masks = {}
        for name, mask in boxes(self.x[i],self.y[i]).items():
            self.masks[name] = mask & low(self.ref)
            self.masks[name+'_higher'] = mask & (self.ref>200)
        self.anchors = {}
        for name,(q,lon,lat) in subregions(g,i).items():
            self.masks[name] = q
            ok = q & (self.paths['key']>=0).all(0)
            if ok.any():
                d = ((self.x[i]-lon)*np.cos(np.radians(lat)))**2+(self.y[i]-lat)**2
                self.anchors[name] = int(np.argmin(np.where(ok,d,np.inf)))
        self.idx = equirect_nodes(g,720)

    def read(self, sim, st, *, trace_material=False, gates=False):
        """Use the control's sampling positions for every branch, even after host changes."""
        t, g, a = int(-sim.t), self.g, self.a
        p = self.paths
        i = p['modern']
        w, key = p['world'][t],p['key'][t]
        f = bed_fields(sim, st)
        z = f['z']
        marine = marine_surface(z,g)[0]
        main = main_water(z,g)
        small = {k:v[w] for k,v in f.items()}
        if t in AGES:
            small['ref_z'] = read_earth_at(self.x[w],self.y[w],t)
            small['ref_wet'] = small['ref_z']<=0
        else:
            small['ref_z'] = small['ref_wet'] = np.full(len(i),np.nan)
        if trace_material:
            byid = {pl.id:pl for pl in sim.plates}
            for attr in ['thick','sed','cont','under']:
                y = np.zeros(len(i))
                for pid in np.unique(key[key>=0]//g.size):
                    j = (key//g.size)==pid
                    y[j] = getattr(byid[pid],attr)[key[j]%g.size]
                small['plate_'+attr] = y
            small['same'] = st['plate_id'][w]==key//g.size
            small['moved'] = p['moved'][t]
            small['hidden'] = p['hidden'][t]
        if gates:
            access = priority_flood(z, main & (z < -1500.), np.zeros(g.size,bool),g.nbr,0.)
        ss = {k:u[w] for k,u in [('raw',z),('marine',marine)]}
        for name,m in self.masks.items():
            q = m & (key>=0)
            if not q.any():
                continue
            j = w[q]
            area = a[q].sum()
            weights = a[q]/area
            row = dict(age=t,region=name, area=area, sea=sim.sea_level, load_sea=sim.loading_sea_level,
                       presea=getattr(sim,'diagnostic',{}).get('presea',np.nan),
                       main=a[q & main[w]].sum(), missing=a[q & ~small['cont']].sum(),
                       host=int(np.bincount(p['host'][t,q],weights=a[q]).argmax()))
            row.update({k:weights@v[q] for k,v in small.items()})
            for label,v in ss.items():
                row[label+'_wet'] = a[q & (v<=0)].sum()
                row[label+'_low'] = a[q & low(v)].sum()
                row[label+'_high'] = a[q & (v>500)].sum()
                # Adjacency on the modern reference footprint.
                select = np.zeros(g.size,bool)
                select[i[q & low(v)]] = True
                row[label+'_patch'] = largest(g,g.area/1e12,select) if select.any() else 0.
            row.update(fixed_raw=a[m & (z[i]<=0)].sum(), fixed_marine=a[m & (marine[i]<=0)].sum(),
                       gate=-1, sill=np.nan, lon=np.nan, lat=np.nan, node=-1, anchor_z=np.nan)
            if gates and name in self.anchors:
                node = w[self.anchors[name]]
                sill = access[node]
                sites = np.array([node]) if sill==z[node] else np.flatnonzero(z==sill)
                row.update(sill=sill, node=node, anchor_z=z[node])
                if len(sites)==1:
                    gate = sites.item()
                    row.update(gate=gate,lon=self.x[gate],lat=self.y[gate])
            yield row

    def profiles(self,sim,st,arm):
        for lon in LONGITUDES:
            yield profile(st['elevation_m'],self.idx,lon,arm,int(-sim.t))


def instrument(sim, cls=Steps):
    sim.__class__ = cls
    sim.moves = []


def one_part(begin,end):
    reg, traces, profiles = None, [], []
    belt = None

    def observe(sim, hosts, st):
        nonlocal reg, belt
        t = int(-sim.t)
        if reg is None:
            reg = Regions(sim.g)
            belt = Belt(sim.g)
        if t < begin or t==250:
            traces.extend(reg.read(sim,st,trace_material=True,gates=True))
            if t in AGES:
                profiles.extend(reg.profiles(sim,st,'control'))
            if t < 115:
                belt.add(sim,hosts,st,'control')
        instrument(sim)
        if t%10==0:
            print(begin, t, flush=True)

    if begin==250:
        sim, hosts, short = start()
        rows = [json.loads(r) for r in (ROOT/'forced/history.jsonl').read_text().splitlines()]
        checks = reference()
        for t in range(250,239,-1):
            info = {}
            if t<250:
                hosts,info = advance(sim,hosts,short,t+1)
            st = sim.state()
            check_frame(ROOT,st,rows[250-t],sim,info)
            if digest(st)!=checks[str(t)]:
                raise ValueError('Different prefix state')
            observe(sim,hosts,st)
    else:
        control(begin,end,observe)
    folder = OUT/'control'
    belt.write(folder,begin)
    save(folder/f'regions-{begin}.csv',traces)
    if profiles:
        save(folder/f'profiles-{begin}.csv',profiles)


def timeline():
    folder = OUT/'control'
    folder.mkdir(exist_ok=True)
    parts = (250,240,200,165,130,90,51,25,0)
    with ProcessPoolExecutor(6) as pool:
        jobs = [pool.submit(one_part,a,b) for a,b in zip(parts,parts[1:])]
        for job in jobs:
            job.result()
    for tag in ('regions','profiles','contacts'):
        lines = []
        for begin in parts[:-1]:
            path = folder/f'{tag}-{begin}.csv'
            if path.exists():
                chunk = path.read_text().splitlines()
                if lines and lines[0]!=chunk[0]:
                    raise ValueError('Inconsistent columns')
                lines.extend(chunk[1:] if lines else chunk)
        (folder/f'{tag}.csv').write_text('\n'.join(lines)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['paths','control'])
    if parser.parse_args().action=='paths':
        trace()
    else:
        timeline()
