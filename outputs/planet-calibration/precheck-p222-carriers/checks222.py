"""Check rigid interiors, surface geography and modern lowland response."""
import numpy as np
from audit222 import OUT, OLD, ROOT, CACHE, sample, save, grid, load, distance, CubeSphere
from locations import pg,reconstruction
from planet_grid.fields import equirect_nodes
from planet_reviews.atlas_terrain import reduce_grid
from planet_reviews.geography import marine_surface, wmedian
from scripts.earth_history import read_earth
from measure import regions
from inspect222 import inputs


def blocks():
    cells,xyz,tr,topo,use = sample()
    l = load('locations',OLD)
    a = load('stages',OLD)
    np.testing.assert_array_equal(use,l['use'])
    rot,_ = reconstruction()
    v = topo['xyz'][:151,use]
    bad = distance(v[-1],tr['pos'][150,use])>250
    idx = np.argmax(a['defect']>5,axis=0)
    rows = []
    for j in np.flatnonzero(bad & (l['kind'][idx,np.arange(len(use))]==2)):
        t = int(idx[j])
        plate = int(l['pid'][t,j])
        r = rot.get_rotation(t+1,plate,t,use_identity_for_missing_plate_ids=False)
        with np.load(ROOT/f'stages/{t+1:03}.npz') as f:
            available = plate in f['ids']
        miss = distance(np.array((r*pg.PointOnSphere(*v[t,j])).to_xyz()),v[t+1,j]) if r else np.nan
        rows.append(dict(site=use[j]+1,younger=t,block=plate,rotation_exists=int(r is not None),
                         in_stage=int(available),host=a['host'][t,j],carrier_error=a['defect'][t,j],
                         network_error=a['network_error'][t,j],block_error=miss))
    assert len(rows)==34
    save(OUT/'blocks.csv',rows)


def terrain():
    idx = equirect_nodes(CubeSphere(217),720)
    g = grid(180)
    w = g.area/1e6
    cells,xyz,tr,topo,use = sample()
    masks = regions(cells)
    terr,low = [],[]
    frames = {}
    for t in range(0,86,5):
        with np.load(CACHE/f'{t:03}.npz') as f:
            original = f['z']
        earth = read_earth(t).ravel()
        for name in ['control','p40','p85']:
            if t==85:
                field = original
            else:
                path,info = inputs(name,t)
                with np.load(info) as f:
                    field = f['z']
            if name=='control':
                np.testing.assert_allclose(field,original,rtol=1e-6,atol=1e-3)
            raw = reduce_grid(field[idx],4).ravel()
            if t==0:
                frames[name] = raw.reshape(180,360)
            for mode in ['raw','marine']:
                z,ref = (raw,earth) if mode=='raw' else (marine_surface(raw,g)[0],marine_surface(earth,g)[0])
                dry = z>0
                terr.append(dict(age=t,run=name,mode=mode,land_pct=100*w[dry].sum()/w.sum(),
                                 median=wmedian(z[dry],w[dry]),peak=field.max(),low_mkm2=w[dry&(z<=200)].sum(),
                                 high_pct=100*w[z>1000].sum()/w[dry].sum()))
                if t>0:
                    continue
                for region,mask in masks.items():
                    sel = cells[mask]
                    low.append(dict(run=name,region=region,mode=mode,area=w[sel].sum(),
                                    flooded=100*np.average(z[sel]<=0,weights=w[sel]),
                                    mae=np.average(abs(z[sel]-ref[sel]),weights=w[sel]),
                                    bias=np.average(z[sel]-ref[sel],weights=w[sel])))
    save(OUT/'terrain.csv',terr)
    save(OUT/'lowlands.csv',low)
    np.savez_compressed(OUT/'modern.npz',**frames,atlas=read_earth(0))


if __name__=='__main__':
    blocks()
    terrain()
