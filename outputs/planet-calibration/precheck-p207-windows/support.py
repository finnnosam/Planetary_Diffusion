"""Separate travel, field evolution and amplification on moving reference columns."""
import argparse
import copy
import csv
from functools import lru_cache

import numpy as np

from planet_grid.fields import rotation,spectrum_field
from planet_tectonics.mantle import measured_power_air_m2,placed_share
from scripts.earth_window_read import field_terms,Regions
from scripts.earth_window_floor import Depth
from scripts.earth_window_branch import simulate,departure
from scripts.earth_windows import ROOT,OUT,CACHE,forced,reference,digest,water
from scripts.earth_event_atlas import main_water,marine_surface,low,largest,save


def factor(m,t):
    f = np.clip((t-m.t0)/m.p['dt_knot_myr'],0.,1.)
    return np.sin(.5*np.pi*f*f*(3.-2.*f))


def residual(m,t):
    return m.air(t)-factor(m,t)*m.flow.h_air


@lru_cache(maxsize=1)
def plate_path(region):
    with (OUT/'control/regions.csv').open() as f:
        return {int(v['age']):int(v['host']) for v in csv.DictReader(f) if v['region']==region}


def frames(age,end,mode):
    result = {age:np.eye(3)}
    for t in range(age,end,-1):
        if mode=='fixed':
            result[t-1] = result[t]
        else:
            with np.load(ROOT/f'stages/{t:03}.npz') as d:
                pid = int(mode) if mode.isdigit() else plate_path(mode)[t-1]
                v = d['omega'][np.flatnonzero(d['ids']==pid).item()]
                length = np.linalg.norm(v)
                step = rotation(v/length,length) if length else np.eye(3)
            result[t-1] = step@result[t]
    return result


class AirMap:
    """Re-evaluate exactly the same spatial draw in a moving coordinate system."""
    def __init__(self,s,age):
        m,t = s.mantle,-age
        pw = measured_power_air_m2()
        source = np.random.default_rng([s.seed,8])
        n = len(m.knots_t)
        z = copy.copy(m)
        unit = np.eye(2*n)
        z.measured = list(unit[:n])
        z.unplaced = list(unit[n:])
        coeff = np.cos(np.arcsin(factor(m,t)))*z._knots_at(z.measured,t)+factor(m,t)*z._knots_at(z.unplaced,t)
        self.draws = []
        for c,scale in zip(coeff,[pw]*n+[pw*(1.-placed_share(len(pw)-1))]*n,strict=True):
            if abs(c)>1.e-12:
                self.draws.append((c,scale,source.bit_generator.state))
            spectrum_field(s.g.xyz[:2],scale,source)
        expected = residual(m,t)
        np.testing.assert_allclose(self.at(s.g.xyz),expected,atol=1e-6,rtol=0.)
        self.initial = expected

    def at(self,xyz):
        rng = np.random.default_rng(0)
        result = np.zeros(len(xyz))
        for c,p,state in self.draws:
            rng.bit_generator.state = state
            result += c*spectrum_field(xyz,p,rng)
        return result


def history(age,end,mode):
    def init(sim,h,out):
        m = sim.mantle
        transform = frames(age,end,mode)
        field = AirMap(sim,age)
        @lru_cache(maxsize=1)
        def advect(t):
            return field.initial if mode=='fixed' or t==-age else field.at(sim.g.xyz@transform[int(-t)])
        m.air = lambda t: factor(m,t)*m.flow.h_air + advect(t)
    dates=(230,217,216,163,162,160,156,152,150,145,144,142,140,134,130,122,114,110,100,22,21,20,15,10)
    simulate(f'support-{age}-{mode}',age,end,initialise=init,collect_maps=True,after=Depth(end),
             keep=tuple(k for k in dates if end<=k<=age))


def coefficients(s):
    t = s.t
    m = s.mantle
    r = residual(m,t)
    air = m.air(t)
    dry = air+m.swells(t)
    k = s.p['rho_mantle']/(s.p['rho_mantle']-s.p['rho_water'])
    w = np.where(np.abs(s.dyn-dry)<1.e-8,1.,k)
    np.testing.assert_allclose(s.dyn,air*w+m.swells(t),atol=1e-7,rtol=0.)
    return r,w


def direct(age,end):
    sim,h,_ = departure(age)
    reg = Regions(sim.g)
    g = sim.g
    field = AirMap(sim,age)
    start,wet = coefficients(sim)
    p = reg.paths
    w0,w1 = p['world'][[age,end]]
    z0 = sim._surface[1][w0]
    a = reg.a
    x = p['modern']
    if end==0:
        del sim,h
        sim,h,_ = departure(1)
        forced.drive(sim,h,ROOT/'stages',1)
    elif (CACHE/f'restart-{end:03}.npz').exists():
        del sim,h
        sim,h,_ = departure(end)
    else:
        assert age-end<=2
        for t in range(age,end,-1):
            h,_ = forced.drive(sim,h,ROOT/'stages',t)
    assert digest(sim.state())==reference()[str(end)]
    water(sim)
    after,w = coefficients(sim)
    u,v = wet[w0],w[w1]
    space = .5*((after[w1]-after[w0])+(start[w1]-start[w0]))
    time = .5*((after[w1]-start[w1])+(after[w0]-start[w0]))
    wet_delta = .5*(v-u)*(start[w0]+after[w1])
    np.testing.assert_allclose((space+time)*.5*(v+u)+wet_delta,after[w1]*v-start[w0]*u,atol=1.e-7)
    f = copy.copy(sim)
    f.sea_level = sim.loading_sea_level
    modes = ['Europe','701'] if age>=210 else ['801','Amazon' if age>144 else '201']
    alt = dict(control=after,fixed=start,**{k:field.at(g.xyz@frames(age,end,k)[end]) for k in modes})
    rows = []
    for k in [*alt,'dry_residual','remove_residual']:
        if k=='dry_residual':
            f.dyn = sim.dyn+(1.-w)*after
        elif k=='remove_residual':
            f.dyn = sim.dyn-w*after
        else:
            f.dyn = sim.dyn+w*(alt[k]-after)
        z,sh,sea = f.surface()
        if k=='control':
            np.testing.assert_array_equal(z,sim._surface[1])
        np.testing.assert_allclose(g.area@np.maximum(-z,0.)/1e9,sim.p['water_volume_km3'],rtol=1.e-7)
        ocean = main_water(z,g)
        marine = marine_surface(z,g)[0]
        for region,q in reg.masks.items():
            m = q&(p['key'][age]>=0)
            if not m.any():
                continue
            def mean(x):
                return np.average(x[m],weights=a[m])
            ok = np.zeros(g.size,bool)
            ok[x[m&low(marine[w1])]] = True
            rows.append(dict(start=age,end=end,region=region,arm=k,area=a[m].sum(),z0=mean(z0),z=mean(z[w1]),sea=sea,
                             delta=mean(z[w1]-z0),time=mean(time),space=mean(space),
                             wet_change=mean(wet_delta),time_loaded=mean(time*.5*(u+v)),space_loaded=mean(space*.5*(u+v)),
                             forcing=mean(after[w1]*v-start[w0]*u),raw=a[m&(z[w1]<=0)].sum(),main=a[m&ocean[w1]].sum(),
                             marine=a[m&(marine[w1]<=0)].sum(),retained=a[m&low(marine[w1])].sum(),
                             high=a[m&(z[w1]>500)].sum(),patch=largest(g,g.area/1e12,ok)))
    save(OUT/f'support-{age}-{end}.csv',rows)
    print(age,end,'done',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('age',type=int)
    p.add_argument('end',type=int)
    p.add_argument('modes',nargs='*')
    args = p.parse_args()
    for mode in args.modes or ['direct']:
        if mode=='direct':
            direct(args.age,args.end)
        else:
            history(args.age,args.end,mode)
