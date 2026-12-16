"""Co-locate site classifications on Müller paths and audit original positions separately."""
import numpy as np

from sources import (AGES, BASE, RUN, OUT, PREFIX, ZIP, ICE, LAND, MOUNTAIN, SEA, TemporaryDirectory,
                     ZipFile, Path, pg, seeds, distance, grid, history, load, save, selections, strict)
from scripts.earth_frame import reference_rotation, _rotation
from scripts.historical_start import reconstruction
from measure import bins
from scripts.earth_history import read_earth


def assign(data, ics=False):
    starts, ends = data['spans'].T[2:4] if ics else data['spans'].T[:2]
    # Bin endpoints go to the younger map. There is no modern Cao map.
    matches = (AGES[:,None] <= starts) & (AGES[:,None] > ends)
    np.testing.assert_array_equal(matches.sum(1), AGES>0)
    ix = matches.argmax(1)
    dates, flags, ids = [data[n][ix] for n in ('dates','flags','plates')]
    dates[0], flags[0], ids[0] = -1, 0, -1
    return dates, flags, ids


def matthews(ids, xyz, muller):
    """Per-date plate assignments are not a continuous Matthews lineage."""
    result = np.full((len(AGES), *xyz.shape),np.nan)
    with TemporaryDirectory(dir=OUT) as tmp, ZipFile(ZIP) as z:
        paths = []
        for span in ['250-0','410-250']:
            name = f'Global_EB_{span}Ma_GK07_Matthews++.rot'
            path = Path(tmp)/name
            path.write_bytes(z.read(PREFIX.rsplit('/',2)[0]+'/'+name))
            paths.append(str(path))
        model = pg.RotationModel(paths)
        for i,t in enumerate(AGES):
            frame = reference_rotation(muller,model,int(t))
            for k in np.unique(ids[i][ids[i]>0]):
                r = _rotation(model,int(k),int(t))
                if r is not None:
                    sel = ids[i]==k
                    result[i,sel] = xyz[sel]@r.T@frame
                    if k==701:
                        np.testing.assert_allclose(result[i,sel],xyz[sel]@_rotation(muller,701,int(t)).T,
                                                   atol=1.e-9)
    return result


def categories(flags):
    terrestrial = (flags & (LAND|MOUNTAIN)) != 0
    wet = (flags & SEA) != 0
    ambiguous = (flags & ICE != 0) | (terrestrial == wet)
    return np.where(ambiguous, -1, wet).astype(np.int8)


def inputs():
    cells, xyz = seeds()
    tr, data = load('tracks',RUN), load('classes',OUT)
    strict(tr,history(tr))
    topo, atlas = load('topology'), load('atlas')
    for d in (data,tr,topo,atlas):
        np.testing.assert_array_equal(d['cells'],cells)
    fields = load('fields',RUN)
    paleo, target, sim = fields['world'], topo['xyz'][AGES], tr['pos'][AGES]
    z = fields['z']
    np.testing.assert_allclose(paleo,np.einsum('tnj,tjk->tnk',atlas['xyz'],atlas['frame']))
    # Re-sample the native terrain to catch a transposition or a wrong-frame lookup.
    for i,t in enumerate(AGES):
        p = atlas['xyz'][i]
        ok = np.isfinite(p[:,0])
        np.testing.assert_array_equal(ok, np.isfinite(z[0,0,i]))
        np.testing.assert_array_equal(read_earth(int(t)).ravel()[bins(p[ok])],z[0,0,i,ok])
    assert not np.any(np.isfinite(z[0,1,1:]) & tr['hidden'][AGES[1:]])
    dates, flags, ids = assign(data)
    other = matthews(ids,xyz,reconstruction()[0])
    pos = np.array([paleo,other,target,sim])
    return cells, dates, flags, ids, pos, z, data


def metrics(cells, dates, flags, ids, pos, z, scale, priority=False):
    w = grid(180).area[cells]/1e6
    cao = categories(flags)
    if priority:
        # Sensitivity to the published drawing order. Keep ice excluded.
        cao[(flags & ICE == 0) & (flags & (LAND|MOUNTAIN) != 0)] = 0
    gaps = distance(pos[:3],pos[3])
    cross = distance(pos[:2],pos[2])
    rows = []
    for region,m in selections(cells).items():
        for i,t in enumerate(AGES):
            located = m & np.isfinite(gaps[:,i]).all(0)
            for mode,(a,b) in zip(['raw','marine'],z[:,:,i]):
                pair = located & np.isfinite(a+b)
                ok = pair & (cao[i]>=0)
                area = w[ok].sum()
                r = dict(region=region, age=t, scale=scale, map_ma=dates[i], mode=mode, total=w[m].sum(),
                         located=w[located].sum(), surface=w[pair].sum(), matched=area, sites=ok.sum(),
                         no_class=w[m & (flags[i]==0)].sum(), mixed_id=w[m & (ids[i]==-2)].sum(),
                         ice=w[m & (flags[i]&ICE!=0)].sum(),
                         overlap=w[m & (flags[i]&SEA!=0) & (flags[i]&(LAND|MOUNTAIN)!=0)].sum())
                for name,g in zip(['atlas','matthews','muller','atlas_to_muller','matthews_to_muller'],
                                  [*gaps,*cross]):
                    r[name+'_km'] = np.average(g[i,ok],weights=w[ok]) if area else np.nan
                x,y,s = a<=0, cao[i]==1, b<=0
                for name,mask in dict(atlas_wet=x, cao_wet=y, sim_wet=s, disputed=x!=y,
                                      both_dry_sim_wet=~x&~y&s, both_wet_sim_dry=x&y&~s,
                                      contested_wet=(x!=y)&s).items():
                    r[name] = w[ok & mask].sum()
                rows.append(r)
    return rows


if __name__ == '__main__':
    cells, dates, flags, ids, pos, z, data = inputs()
    np.savez_compressed(OUT/'paired.npz',cells=cells,dates=dates,flags=flags,ids=ids,pos=pos,z=z)
    rows = metrics(cells, dates, flags, ids, pos, z, 'original')
    rows.extend(metrics(cells, dates, flags, ids, pos, z, 'land-first',True))
    dates, flags, ids = assign(data,True)
    pos[1] = matthews(ids,seeds()[1],reconstruction()[0])
    rows.extend(metrics(cells, dates, flags, ids, pos, z, 'ICS2016'))
    save(OUT/'matched.csv',rows)
