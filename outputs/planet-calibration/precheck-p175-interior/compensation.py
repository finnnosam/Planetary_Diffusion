"""Frozen surface and common phase ensemble for a replayed inherited history."""
import json
import sys
import time
import numpy as np

from ensemble import sample, OUT, ROOT, masks, restored
from scripts.historical_start import historical, Driven
from planet_tectonics.isostasy import sea_level_for_volume
from planet_tectonics.lithosphere import elevation_term, water_loaded_term

DATES = tuple(range(250,-1,-10))


def slope(x,y,w):
    dx = x-np.average(x,weights=w)
    dy = y-np.average(y,weights=w)
    return float(np.sum(w*dx*dy)/np.sum(w*dx**2))


def surface_fn(s):
    """Reuse a single flexure solve when only the lagged dynamic relief changes."""
    p, w = s.p, s.world
    assert p['lithosphere']=='thermal_age' and p['mantle_water_rule']=='lagged'
    old = s.dyn
    try:
        s.dyn = np.zeros_like(old)
        p['lithosphere'] = 'none'
        base,_,level = s.surface()
    finally:
        s.dyn = old
        p['lithosphere'] = 'thermal_age'
    base = base+level
    dl = np.where(w['cont'],elevation_term(s.t-w['therm'],p),0.)
    loading = s.sea_level
    def evaluate(dyn):
        z = base+water_loaded_term(base,dl,p,dyn,loading)+dyn
        return z-sea_level_for_volume(z,s.g.area,p['water_volume_km3']*1e9)
    return evaluate


def verify(s,dyn,z):
    old = s.dyn
    try:
        s.dyn = dyn
        np.testing.assert_allclose(z,s.surface()[0],atol=1e-6,rtol=0)
    finally:
        s.dyn = old


def account(s,residual):
    mask = masks(s)['interior']
    area = s.g.area[mask]
    evaluate = surface_fn(s)
    z = evaluate(s.dyn)
    bare = evaluate(s.dyn-residual)
    verify(s,s.dyn-residual,bare)
    return {k:slope(residual[mask],v[mask],area) for k,v in
            dict(height=z, no_background=bare, crust=s.world['thick'], sediment=s.world['sed']).items()}


def run(dates):
    root = ROOT/'warm'
    prior,_ = historical(root/'initial.npz',0,sim_class=Driven,slabs=root/'slabs.npz')
    s,_ = restored(root,None,True)
    m = s.mantle
    held = m._knots_at(m.unplaced,-250)
    np.testing.assert_array_equal(prior.dyn,s.dyn)
    result = dict(prior=account(prior,held),fit=account(s,held),series={})
    print('before and after',result['prior'],result['fit'],flush=True)
    del prior
    draws = [sample(m,250,i) for i in range(1,17)]
    ratio = s.p['rho_mantle']/(s.p['rho_mantle']-s.p['rho_water'])
    start = time.monotonic()
    for age in range(250,min(dates)-1,-1):
        if age<250:
            m.advance(-age,1.)
        if age not in dates:
            continue
        path = OUT/f'surface{age:03}.npz'
        while not path.exists() or path.stat().st_size==0:
            if time.monotonic()-start>2100:
                raise TimeoutError(path)
            time.sleep(3)
        # The replay publishes its complete step log after all files are closed.
        while json.loads((OUT/'log250.jsonl').read_text().splitlines()[-1])['t']>age:
            if time.monotonic()-start>2100:
                raise TimeoutError(path)
            time.sleep(1)
        with np.load(path) as d:
            s.world = {k:d[k] for k in ('cont','thick','sed','therm','born')}
            s.t,s.dyn,s.sea_level = -age,d['dyn'],float(d['loading'])
            z,air = d['z'],d['air']
        swell = m.swells(-age)
        amp = np.where(abs(s.dyn-(air+swell))>abs(s.dyn-(ratio*air+swell)),ratio,1.)
        np.testing.assert_allclose(amp*air+swell,s.dyn,atol=1e-8,rtol=0)
        background = m._knots_at(m.unplaced,-age)
        other = s.dyn-amp*background
        evaluate = surface_fn(s)
        verify(s,s.dyn,z)
        np.testing.assert_allclose(evaluate(s.dyn),z,atol=1e-6,rtol=0)
        far = masks(s)['interior']
        a = s.g.area[far]
        def measure(field):
            y = evaluate(other+amp*field)[far]
            return [float(100*np.average(y<=0,weights=a)),float(100*np.average(y < -500,weights=a)),
                    float(np.average(y,weights=a))]
        verify(s,other+amp*held,evaluate(other+amp*held))
        row = dict(actual=measure(background), held=measure(held), zero=measure(0.),
                   draws=[measure(m._knots_at(k,-age)) for k in draws],
                   compensation=slope(held[far],evaluate(other)[far],a))
        result['series'][age] = row
        print(age,'deep actual, held, no residual, redraw median, initial slope',
              np.round([row['actual'][1],row['held'][1],row['zero'][1],np.median(row['draws'],axis=0)[1],
                        row['compensation']],2),flush=True)
        (OUT/'compensation.json').write_text(json.dumps(result,allow_nan=False,indent=2))


if __name__=='__main__':
    run([int(x) for x in sys.argv[1:]] or DATES)
