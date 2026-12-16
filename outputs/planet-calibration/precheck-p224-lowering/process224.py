"""One-Myr height and process budgets on the same surviving land centres."""
import sys
import numpy as np
from record224 import OUT, NAMES, ROOT, RUN, forced, grid
from planet_tectonics.lithosphere import elevation_term, submerged_increment
from planet_tectonics.isostasy import sea_level_for_volume
from planet_reviews.geography import wmedian, marine_surface
from planet_grid.fields import nearest_nodes, equirect_nodes
from planet_reviews.atlas_terrain import reduce_grid
from scripts.earth_event_atlas import save


def read(name):
    with np.load(OUT/(name+'.npz')) as f:
        return dict(f)


def solve(sim, d, t, dyn, **kwargs):
    sim.t = -t
    sim.sea_level = float(d['loading'])
    sim.world = {k:d[k] for k in ('cont','therm','born','thick','sed')}
    sim.dyn = dyn
    z, _, sea = sim.surface(**kwargs)
    np.testing.assert_allclose(np.maximum(-z,0)@sim.g.area/1e9,sim.p['water_volume_km3'],rtol=1e-7)
    return z+sea, sea


def frame(sim,t,a,d):
    p,g = sim.p,sim.g
    assert p['thermal_water_rule']=='below' and p['mantle_water_rule']=='lagged'
    j = d['nodes']
    sea, s0 = float(d['sea']), float(d['loading'])
    ground = d['z']+sea
    dyn = d['dyn']
    z, level = solve(sim,d,t,dyn)
    np.testing.assert_allclose(z,ground,rtol=0,atol=1e-7)
    np.testing.assert_allclose(sea,level,rtol=0,atol=1e-7)
    cont = d['cont']
    dl = np.where(cont,elevation_term(-t-d['therm'],p),0.)
    thermal = -submerged_increment(ground-s0,-dl,p)
    base = ground-dyn-thermal
    air,swell = d['air'],d['swell']
    water = dyn-air-swell
    def branch(h):
        q = base+h+submerged_increment(base+h-s0,dl,p)
        level = sea_level_for_volume(q,g.area,p['water_volume_km3']*1e9)
        return q[j], np.full(len(j),level)
    no_slab, no_sea = branch(swell)
    no_extra, plain_sea = branch(air+swell)
    no_sed, bare_sea = solve(sim,d,t,dyn,sed=np.zeros(g.size))
    bare_base = no_sed+submerged_increment(no_sed-s0,-dl,p)-dyn
    # Re-solve the original surface with a constant loading datum to isolate its lagged effect.
    flat,_ = solve(sim,dict(d,loading=-200.),t,dyn)
    q = np.where((a['key'][t]>=0)[:,None],a['pos'][t],a['xyz'])
    nb = np.column_stack((j,g.nbr[j]))
    r2 = ((g.xyz[nb]-q[:,None])**2).sum(2)
    weights = np.where(nb>=0,1/(r2+1e-18),0.)
    smooth = np.sum(ground[nb]*weights,1)/weights.sum(1)
    idx = equirect_nodes(g,720)
    raw = reduce_grid(d['z'][idx],4).ravel()
    marine = marine_surface(raw,grid(180))[0]
    lon = np.degrees(np.arctan2(q[:,1],q[:,0]))
    lat = np.degrees(np.arcsin(q[:,2].clip(-1,1)))
    cell = np.floor(90-lat).astype(int).clip(0,179)*360+np.floor(180+lon).astype(int)%360
    if t==0:
        cell = a['cells']
    row = dict(ground=ground[j],sea=np.full(len(j),sea),z=d['z'][j],smooth=smooth,
               base=base[j],air=air[j],wet_extra=water[j],swell=swell[j],thermal=thermal[j],
               dry_thermal=dl[j],thick=d['thick'][j],sed=d['sed'][j],bare=bare_base[j],
               no_slab=no_slab,no_sea=no_sea,no_extra=no_extra,plain_sea=plain_sea,
               no_sed=no_sed[j],bare_sea=np.full(len(j),bare_sea),flat=flat[j],
               raw=raw[cell],marine=marine[cell],cont=cont[j],nodes=j,
               modern_air=air[nearest_nodes(g,a['xyz'])])
    for k in ['gap','in_thick','in_sed','in_cont','rift','flow','pre_erosion','erosion','deposit',
              'early_z','reader','wet','post_rift']:
        row[k] = d.get(k,np.full(len(j),np.nan))
    row['exact'] = row['reader']==a['key'][t]
    return row


def build(bottom):
    sim,_ = forced.resume(ROOT,85,RUN)
    a = read('points')
    (OUT/'sample').mkdir(exist_ok=True)
    for t in range(85,bottom-1,-1):
        dest = OUT/f'sample/{t:03}.npz'
        row = frame(sim,t,a,read(f'{t:03}'))
        np.savez_compressed(dest,**row)
        if t%5==0:
            print('sampled', t, flush=True)


def series():
    a = read('points')
    rows = [read(f'sample/{t:03}') for t in range(86)]
    x = {k:np.stack([r[k] for r in rows]) for k in rows[0]}
    x['sed_support'] = x['base']-x['bare']
    x['slab_effect'] = x['ground']-x['no_slab']
    x['wet_effect'] = x['ground']-x['no_extra']
    x['sed_effect'] = x['ground']-x['no_sed']
    x['load_effect'] = x['ground']-x['flat']
    x['tect'] = x['pre_erosion']-x['post_rift']-x['flow']-x['rift']
    x['remap'] = x['in_thick']-np.vstack([x['thick'][1:],x['thick'][-1]])
    x['sed_remap'] = x['in_sed']-np.vstack([x['sed'][1:],x['sed'][-1]])
    return a,x


def aggregate(a,x):
    rows = []
    for n,name in enumerate(NAMES):
        sel = (a['region']==n)&(a['key'][85]>=0)
        w = a['area'][sel]
        for t in range(86):
            r = dict(region=name,age=t,sites=sel.sum(),area=w.sum())
            for k,arr in x.items():
                if k not in ('nodes','reader'):
                    r[k] = np.average(arr[t,sel],weights=w)
            for k in ['z','raw','marine']:
                r['wet_'+k] = 100*np.average(x[k][t,sel]<=0,weights=w)
            if t<85:
                dh = x['ground'][t,sel]-x['ground'][t+1,sel]
                r['step'] = np.average(dh,weights=w)
                r['median_step'] = wmedian(dh,w)
                r['falling_pct'] = 100*np.average(dh<0,weights=w)
            rows.append(r)
    save(OUT/'history.csv',rows)


if __name__ == '__main__':
    bottom = int(sys.argv[1]) if len(sys.argv)>1 else 0
    build(bottom)
    if not bottom:
        aggregate(*series())
