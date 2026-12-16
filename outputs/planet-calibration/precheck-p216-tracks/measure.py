"""Same-resolution maps, moving modern footprints, and forward inundation tests."""
import hashlib

import numpy as np

from collect import OUT, CACHE
from reference import AGES, seeds
from sea import SEA
from tracks import distance
from planet_grid.fields import equirect_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import grid, reduce_grid
from planet_reviews.geography import marine_surface, wmedian
from scripts.earth_event_atlas import boxes, save
from scripts.earth_history import read_earth
from scripts.earth_frame import comparison_maps


def curves(sea):
    p = OUT/'Haq2024_Hybrid_SealevelCurve_Longterm.dat'
    assert hashlib.sha256(p.read_bytes()).hexdigest() == 'b5a26a5a809f21c4add5eb50d9dd70243ce96c25b61cb00847eee87f3396feb0'
    t,h = np.loadtxt(p).T
    return dict(sim=sea[AGES]-sea[0], haq=np.interp(AGES,t,h,right=np.nan)-h[0],
                modern=np.interp(AGES,SEA[:,0],SEA[:,1]), continental=np.interp(AGES,SEA[:,0],SEA[:,2]))


def regions(cells):
    ref = read_earth(0).ravel()[cells]
    low = ref <= 200
    return dict(Land=ref>0, Lowlands=low,
                **{k:m & low for k,m in boxes(cells%360-179.5,89.5-cells//360).items()})


def bins(pos):
    lon = np.degrees(np.arctan2(pos[:,1],pos[:,0]))
    lat = np.degrees(np.arcsin(pos[:,2].clip(-1,1)))
    return np.floor(90-lat).astype(int).clip(0,179)*360+np.floor(180+lon).astype(int)%360


def load(name,out=OUT):
    with np.load(out/(name+'.npz')) as d:
        return dict(d)


def maps(tr,atlas,out=OUT):
    cells = tr['cells']
    g = CubeSphere(217)
    idx = equirect_nodes(g,720)
    graph = grid(180)
    area = graph.area/1e6
    earth = [read_earth(int(t)) for t in AGES]
    vals = np.full((2,2,len(AGES),len(cells)),np.nan)
    rows, frames = [], []
    for i,(aligned,_) in enumerate(comparison_maps(AGES,earth)):
        t = AGES[i]
        with np.load(CACHE/f'{t:03}.npz') as f:
            sim = reduce_grid(f['z'][idx],4)
            c = reduce_grid(np.unpackbits(f['cont'])[:g.size][idx],4).ravel()
        frames.append([aligned,sim])
        row = dict(age=t)
        for side,(name,z) in enumerate([('earth',earth[i]),('sim',sim)]):
            pos = atlas['xyz'][i] if side == 0 else tr['pos'][t]
            ok = np.isfinite(pos[:,0])
            if side:
                ok &= ~tr['hidden'][t]
            if not t:
                ok[:] = True
            j = cells if not t else bins(pos[ok])
            raw = z.ravel()
            for mode,h in enumerate([raw,marine_surface(raw,graph)[0]]):
                vals[mode,side,i,ok] = h[j]
                label = ('marine_' if mode else '')+name
                row[label+'_dry'] = area[h>0].sum()
                if side:
                    row[label+'_continental'] = area@c
                    row[label+'_shelf'] = area@(c*(h<=0))
        data = SEA[SEA[:,0]==t]
        if len(data):
            row.update(published_dry=data[0,3],published_continental=data[0,4])
        rows.append(row)
    save(out/'globe.csv',rows)
    world = np.einsum('tnj,tjk->tnk',atlas['xyz'],atlas['frame'])
    np.savez_compressed(out/'fields.npz',z=vals, frames=frames, world=world)
    return vals


def pct(x,w):
    return 100*(w@x)/w.sum() if w.sum() else np.nan


def moving(tr,topo,vals,w,masks,out=OUT):
    rows = []
    for mode,z in zip(['raw','marine'],vals):
        for name,mask in masks.items():
            for i,t in enumerate(AGES):
                a,b = z[:,i]
                ok = np.isfinite(a+b) & mask
                q = w*ok
                strict = q*tr['surface'][t]
                rows.append(dict(region=name,age=t,mode=mode,area=w[mask].sum(),paired=q.sum(),
                                 coverage=pct(ok,w*mask),earth=pct(a<=0,q),sim=pct(b<=0,q),
                                 excess=pct(b<=0,q)-pct(a<=0,q),extra=q@((b<=0)&(a>0)),
                                 missed=q@((a<=0)&(b>0)),strict_area=strict.sum(),
                                 strict_excess=pct(b<=0,strict)-pct(a<=0,strict),
                                 earth_all=pct(a<=0,w*(mask&np.isfinite(a)))))
    save(out/'moving.csv',rows)
    steps = []
    world = np.load(out/'fields.npz')['world']
    ever = np.zeros(len(w),bool)
    seen = np.logical_or.accumulate(topo['deform'],axis=0)
    for t in range(251):
        a,b,c = topo['xyz'][t],tr['virtual'][t],tr['pos'][t]
        total = distance(a,c)
        ok = np.isfinite(total)
        jump = tr['jump'][t]
        drift = distance(a,tr['anchored'][t])
        first = ~ever & (drift>250)
        ever |= first
        for name,mask in masks.items():
            q = mask & ok
            wt = w[q]
            r = dict(age=t,region=name,paired=wt.sum(),coverage=pct(q,w*mask),
                     remaps=w@(mask & tr['moved'][t] & np.isfinite(jump)),
                     weld_stops=w@(mask & tr['weld'][t]),hidden=w@(mask & tr['hidden'][t]),
                     sea_m=tr['sea'][t]-tr['sea'][0])
            for k,x in [('total',total[q]),('rotation',distance(a[q],b[q])),('remap',distance(b[q],c[q]))]:
                r[k+'_median_km'] = wmedian(x,wt) if wt.size else np.nan
                r[k+'_over250_pct'] = pct(x>250,wt)
            r['deforming_pct'] = pct(seen[t,q],wt)
            r['new_drift_over250'] = w@(q & first)
            r['anchored_median_km'] = wmedian(drift[q],wt) if wt.size else np.nan
            r['anchored_over250_pct'] = pct(drift[q]>250,wt)
            r['atlas_gap_km'] = np.nan
            if t%5==0:
                dist = distance(world[t//5],a)
                valid = mask & np.isfinite(dist)
                if valid.any():
                    r['atlas_gap_km'] = wmedian(dist[valid],w[valid])
            steps.append(r)
    save(out/'motion.csv',steps)


def classify(x,y,ds):
    """Indices 0..3 for new submergence. ds is younger minus older sea level."""
    new = (x>0)&(y<=0)
    sea = x-ds<=0
    land = y+ds<=0
    return np.where(new, np.where(sea,np.where(land,2,0),np.where(land,1,3)),-1)


def events(z,curves,w,masks,tr,out=OUT):
    rows = []
    pairs = [(i,i-1) for i in range(1,len(AGES))]
    pairs += [(i,i-2) for i in range(2,len(AGES),2)]
    pairs += [(50,0),(40,0),(33,26),(23,18),(30,0),(20,0),(16,0),(10,0),(8,0)]
    for i,j in pairs:
        old, young = AGES[i],AGES[j]
        a,b = z[:,i],z[:,j]
        common = np.isfinite(a).all(0)&np.isfinite(b).all(0)
        # Never count a missing endpoint as dry. Restrict simulated changes to real readers.
        common &= tr['key'][young]>=0
        for name,mask in masks.items():
            ok = mask & common
            q = w*ok
            for label,series in curves.items():
                side = int(label=='sim')
                ds = series[j]-series[i]
                if not np.isfinite(ds):
                    continue
                x,y = a[side],b[side]
                dh = y-x+ds
                cat = classify(x,y,ds)
                new = (cat>=0)&ok
                wet = q@(y<=0)
                flooded = w[new].sum()
                r = dict(region=name,older=old,younger=young,curve=label,area=q.sum(),
                         sea_change_m=ds,land_change_m=wmedian(dh[ok],w[ok]) if ok.any() else np.nan,
                         new_land_change_m=wmedian(dh[new],w[new]) if new.any() else np.nan,
                         wet_start=q@(x<=0),wet_end=wet,new=flooded,emerged=q@((x<=0)&(y>0)),
                         sea_rise_only=w@(new&(dh>=0)),land_fall_only=w@(new&(ds<=0)),
                         both_moved=w@(new&(ds>0)&(dh<0)),fixed_sea_wet=q@(y+ds<=0),
                         fixed_land_wet=q@(x-ds<=0))
                for k,key in enumerate(['sea_sufficient','land_sufficient','either','joint']):
                    r[key] = q@(cat==k)
                np.testing.assert_allclose(r['wet_start']+flooded-r['emerged'],wet,atol=1e-9)
                np.testing.assert_allclose(sum(list(r.values())[-4:]),flooded,atol=1e-9)
                np.testing.assert_allclose(r['sea_rise_only']+r['land_fall_only']+r['both_moved'],flooded,atol=1e-9)
                rows.append(r)
    save(out/'events.csv',rows)


if __name__ == '__main__':
    tr,topo,atlas = map(load,['tracks','topology','atlas'])
    cells,xyz = seeds()
    for d in tr,topo,atlas:
        np.testing.assert_array_equal(d['cells'],cells)
    np.testing.assert_allclose(topo['xyz'][0],xyz,atol=1e-10)
    vals = maps(tr,atlas)
    w = grid(180).area[cells]/1e6
    masks = regions(cells)
    s = curves(tr['sea'])
    save(OUT/'sea.csv',[dict(age=t,**{k:v[i] for k,v in s.items()}) for i,t in enumerate(AGES)])
    moving(tr,topo,vals,w,masks)
    events(vals[0],s,w,masks,tr)
