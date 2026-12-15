"""Repeat both targets under the same six uncertain initial fields."""
import numpy as np
from scripts.earth_event_atlas import save
from scripts.earth_relief import _solve, continental_heights
from scripts.historical_start import historical, Driven
from measure import OUT, WIN, ROOT, Regions, REGIONS, CASES, read_earth, sample


def main():
    sim,_ = historical(ROOT/'initial.npz',0,sim_class=Driven)
    g,c = sim.g,sim.world['cont']
    area = g.area[c]
    reg = Regions(g)
    w = reg.paths['world'][250]
    alive = reg.paths['key'][250]>=0
    xyz = np.load(OUT/'smooth.npz')['xyz']
    dem = read_earth(250)
    bare = sim.surface(sed=np.where(c,0.,sim.world['sed']))[0]
    rank = np.argsort(np.lexsort((bare[c],sample(dem,xyz[c]))))
    goal = continental_heights(rank,area,g.area.sum(),dem)
    fits,baseline,results = [],[],[]
    for i in range(7):
        with np.load(WIN/'inversions'/f'initial-{i}.npz') as d:
            sim.mantle.measured[1] = d['field']
            sim.dyn = sim.mantle.topography(sim.t)
            baseline.append(d['thick'])
            if i==1:
                t,_=_solve(sim,c,area,d['target'])
                np.testing.assert_array_equal(t,d['thick'])
        new,info = _solve(sim,c,area,goal)
        if not i:
            with np.load(CASES['smooth']/'relief.npz') as d:
                np.testing.assert_array_equal(new,d['thick'])
        fits.append(dict(draw=i,**info))
        results.append(new)
        print(i,info['rms_m'],info['bound_pct'],flush=True)
    save(OUT/'fits.csv',fits)
    rows=[]
    for name in (*REGIONS,'continental'):
        if name=='continental':
            idx,a=c,area
        else:
            q=alive&reg.masks[name]
            idx,a=w[q],reg.a[q]
        before,after=[np.stack(v[1:])[:,idx]/1000 for v in (baseline,results)]
        weights=a/a.sum()
        diff=after-before
        def rms(x):
            return np.sqrt((x*x)@weights)
        row=dict(region=name,base=rms(before.std(axis=0)),smooth=rms(after.std(axis=0)),
                 change=np.sqrt(np.mean(rms(diff)**2)),mean=np.mean(diff@weights),
                 smallest=min(diff@weights),largest=max(diff@weights))
        print(row)
        rows.append(row)
    save(OUT/'spread.csv',rows)


if __name__=='__main__':
    main()
