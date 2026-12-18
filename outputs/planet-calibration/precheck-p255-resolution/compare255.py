"""Matched sinking and sampling contrasts, without pooling resolutions."""
import numpy as np
from run255 import OUT, base, folder, KEYS, CODES, GRIDS, read, save, R
from cross254 import history,summarize
from compare254 import locations
from compare252 import main as score


def pair(code,grid):
    n,r,l = grid
    info = dict(code=code,n=n,cells=52*r,degree=l)
    old = l==8
    tracks,regions,weights = [],[],[]
    for key in KEYS:
        p = base.OUT/f'{code}-{key}-8-1' if old else folder(code,key,*grid)
        h = history(p)
        row = dict(name=p.name,mode=key,**info,**summarize(p))
        for t in (0,75,125):
            row[f'sd{t}'] = h[t].get('sd',np.nan)
        log = read(p/'checks.csv')
        assert [int(v['t']) for v in log]==list(range(249,-1,-1))
        row['closure'] = max(float(v[k]) for v in log for k in ('tracer','volume','thermal'))
        assert row['closure']<1.e-10
        tracks.append(row)
        with np.load(p/'final.npz') as f:
            assert all(np.isfinite(f[k]).all() for k in ('x','r','a','y'))
            regions.extend(locations(p.name,(R-f['r'])/1000,f['x']))
        with np.load(p/'weights.npz') as f:
            u,v = f['u'],f['v']
            z = f['z'] if not old else np.linspace(300.,2891.,53)
            if old:
                u = u[:,0]
            np.testing.assert_allclose(np.vdot(u,v).real,row['later'],atol=1.e-7,rtol=0)
            weights.append((u.conj(),v,z))
    (a,x,z),(b,y,w) = weights
    np.testing.assert_array_equal(z,w)
    sample = ((b-a)*(x+y)).real*.5
    flow = ((b+a)*(y-x)).real*.5
    p,t = tracks
    delta = t['later']-p['later']
    np.testing.assert_allclose(sample.sum()+flow.sum(),delta,atol=1.e-7,rtol=0)
    deep = (z>=1700)&(z<2500)
    contrast = dict(**info,ppp=p['change'],tpp=t['change'],diff=t['change']-p['change'],
                    earlier=t['first1700']-p['first1700'],sample=sample.sum(),flow=flow.sum(),
                    deep=sample[:,deep].sum(),deep_flow=flow[:,deep].sum(),later=delta)
    for lo,hi in [(1,8),(9,12),(13,16),(17,24)]:
        mask = (base.mf.alm_l(l)>=lo)&(base.mf.alm_l(l)<=hi)
        contrast[f'sample{hi}'] = sample[:,:,mask].sum()
        contrast[f'flow{hi}'] = flow[:,:,mask].sum()
    return tracks,regions,contrast


def main():
    paths,regions,pairs = [],[],[]
    for grid in ((48,1,8),*GRIDS):
        for code in CODES:
            tracks,loc,diff = pair(code,grid)
            paths.extend(tracks)
            regions.extend(loc)
            pairs.append(diff)
    score(OUT)
    assert len(read(OUT/'results.csv'))==2*len(GRIDS)*len(CODES)
    controls = {r['name']:r for r in read(base.OUT/'paths.csv')}
    for row in paths:
        if row['degree']==12:
            prior = controls[row['code']+'-'+row['mode']+'-12-1']
            for k in ('change','lat','depth','first1700','later','smean2','s40rts'):
                assert row[k]==float(prior[k])
    for name,rows in [('paths',paths),('regions',regions),('pairs',pairs)]:
        save(OUT/(name+'.csv'),rows)
    print('closure',max(p['closure'] for p in paths),'motion',max(p['error']+p['error_n'] for p in paths))


if __name__=='__main__':
    main()
