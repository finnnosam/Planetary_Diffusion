"""Compare present anomalies at the same reconstructed trench cells through time."""
from base272 import OUT, LAST, np, mf, CODES, save
from base269 import Study, W, D
from coverage269 import trench_geometry
from compare234 import coords
import ducc0

TIMES = np.arange(10,201,10)
DEPTH = np.arange(700,2301,100)
LOW = (D>=2)&(D<=8)


def mask(p):
    lon,lat = np.unique(np.floor(np.column_stack(coords(p))),axis=0).T
    lon,lat = np.radians(lon+.5),np.radians(lat+.5)
    w = np.cos(lat)
    xyz = np.column_stack([np.cos(lon)*w,np.sin(lon)*w,np.sin(lat)])
    assert len(w)>0
    return mf.point_alm(xyz,w/w.sum(),8),len(w),xyz,w


def rotations(a):
    rng = np.random.default_rng(272)
    yield a
    for _ in range(999):
        az,roll = rng.uniform(0,2*np.pi,2)
        yield ducc0.sht.rotate_alm(a,8,az,np.arccos(rng.uniform(-1,1)),roll)


def main():
    s = Study()
    maps = dict(s.obs)
    for method,folder in [('minmod',LAST),('superbee',OUT/'superbee')]:
        for code in CODES:
            for n in (48,56) if method=='superbee' else (48,):
                with np.load(folder/f'{code}-exchange-{n}-52.npz') as f:
                    maps[f'{code}-{method}-{n}'] = f['x'][0]
    geom = trench_geometry()
    layers = np.abs(s.g.z[None,:]/1000-DEPTH[:,None])<50
    assert (layers.sum(1)==2).all()
    fields = np.stack([(layers@v)[:,LOW]/1.e5 for v in maps.values()])
    # Compare the same spatial band and weight ages at each depth equally.
    fields /= np.sqrt(abs(fields)**2@W[LOW])[:,:,None]/np.sqrt(4*np.pi)
    rows,summary,peaks = [],[],[]
    lon,lat = coords(geom['pos'])
    east = (lon>=100)&(lon<160)&(lat>=20)&(lat<65)
    cutoff = 6371*np.pi/180*.1
    for minimum,omit in [(0.,False),(cutoff,False),(cutoff,True)]:
        use = (geom['speed']*1000>minimum)&~(east&omit)
        cells,sizes,xyz,weights = zip(*(mask(geom['pos'][use&(geom['burial']==t)]) for t in TIMES))
        a = np.stack(list(rotations(np.stack(cells))))[:,:,mf.alm_l(8)>=2]
        y = ((a.conj()*W[LOW])@fields.reshape(-1,LOW.sum()).T).real
        y = y.reshape(len(y),len(TIMES),len(maps),len(DEPTH)).transpose(2,0,1,3)
        # Direct synthesis on occupied cells checks coefficient order and weighting.
        sample = np.zeros(len(D),complex)
        sample[LOW] = fields[0,8]
        direct = [np.average(mf.synthesis(sample,31,p),weights=w) for p,w in zip(xyz,weights)]
        np.testing.assert_allclose(direct,y[0,0,:,8],atol=1.e-8)
        assert np.max(abs(y[:,1:].mean((1,2,3))))<.05
        for i,(name,v) in enumerate(zip(maps,y)):
            for t,n,slice_ in zip(TIMES,sizes,v[0]):
                for z,value in zip(DEPTH,slice_):
                    rows.append(dict(minimum=minimum,omit=omit,name=name,ma=t,cells=n,depth=z,value=value))
            for z,time in zip(DEPTH,TIMES[v[0].argmax(0)]):
                peaks.append(dict(minimum=minimum,omit=omit,name=name,depth=z,ma=time))
            mean = v.mean((1,2))
            res = v-v.mean(1,keepdims=True)
            row = dict(minimum=minimum,omit=omit,name=name,mean=mean[0],p=(mean>=mean[0]).mean(),
                       middle=np.median(TIMES[v[0,:,6:10].argmax(0)]),
                       young=np.median(TIMES[v[0,:, :6].argmax(0)]),
                       old=np.median(TIMES[v[0,:, -6:].argmax(0)]))
            for model,ref in zip(s.obs,y):
                target = ref[0]-ref[0].mean(0)
                corr = (res*target).sum((1,2))/np.linalg.norm(res,axis=(1,2))/np.linalg.norm(target)
                row[model] = corr[0]
                row[model+'P'] = (corr>=corr[0]).mean()
            summary.append(row)
    save(OUT/'time-depth.csv',rows)
    save(OUT/'peaks.csv',peaks)
    save(OUT/'alignment.csv',summary)


if __name__=='__main__':
    main()
