"""Common thermal mass, signed degree-31 columns and geoid operators."""
import sys
import numpy as np
from run257 import PRIOR,OUT,dest,L,R,CODES,base,save,masks
from run256 import score
from global256 import synth,region,observed,MODELS

BOX = dict(atl=23,carib=22,east=28,india=19)
GROUPS = dict(peak=slice(1),other=slice(1,2),pair=slice(2),total=slice(None))
cell,area = region(180)


def columns(z,x):
    v = x[(z>=1700)&(z<2500)].sum(0)
    v[0] = 0.
    y = synth(v,180)
    return {k:(y*area*(cell==i)).sum()/(area*(cell==i)).sum()/1.e6 for k,i in BOX.items()}


def tile(g):
    lon = np.arange(2*g.n)*180/g.n
    lat = 90-(np.arange(g.n)+.5)*180/g.n
    return np.floor((lat[:,None]+90)/30)*6+np.floor(lon/60)


def particles(folder,seed,g,d):
    with np.load(folder/f'sample-{seed}.npz') as f:
        idx,w,ev,entry = (f[k] for k in ('idx','w','ev','initial'))
    live = idx[:,0]>=0
    group = np.argmax(masks(d),axis=0)[ev]
    def binning(index):
        v = np.zeros((3,*g.shape))
        np.add.at(v,(group[live],*index[live].T),w[live])
        np.testing.assert_allclose(v.sum(),w[live].sum(),rtol=1.e-12)
        return v/g.volume
    return binning(idx),binning(np.column_stack([idx[:,0],entry[:,1:]]))


def fields(code,n,g):
    folder = dest(code,n)
    with np.load(folder/'source.npz') as f:
        d = dict(f)
    with np.load(folder/'thermal.npz') as f:
        yield 'normal',f['normal']
        yield 'dry',f['dry']
    samples = [particles(folder,s,g,d) for s in (257,258)]
    for i,p in enumerate(samples):
        yield f'marker{i}',p[0]
    for j,key in enumerate(('advected','entry')):
        yield key,(samples[0][j]+samples[1][j])*.5
    if n==48:
        for tie in (701,101):
            path = OUT/f'{code}-tie{tie}/thermal.npz'
            if path.exists():
                with np.load(path) as f:
                    yield str(tie),f['normal']


def compare(code,n):
    g = base.Thermal(n,1,L)
    box = tile(g)
    with np.load(PRIOR/(code+('-control' if n==48 else '-fine'))/'final.npz') as f:
        z = f['z']
        x = f['full']
    deep = (z>=1700)&(z<2500)
    for mode,labels in fields(code,n,g):
        for name,part in GROUPS.items():
            v = labels[part].sum(0)
            total = v*g.volume
            layer = total[deep].sum(0)
            a = g.thermal(v,31)
            metrics = {}
            if name=='total':
                a[-8:] = x[-8:]
                if mode=='normal':
                    np.testing.assert_allclose(a,x,atol=1.e-7)
                metrics = score(base.endpoint(g,a,'partial'))
            row = dict(code=code,n=n,mode=mode,group=name,mass=total.sum(),deep=layer.sum(),
                       **{k+'_kg':layer[box==i].sum() for k,i in BOX.items()},
                       **columns(z,a[:-8]),metrics=metrics)
            if n==48 and mode=='normal' and name in ('peak','pair'):
                with np.load(PRIOR/f'{code}-control/origin.npz') as f:
                    match = masks(f)[part].any(0)
                    target = f['ans'][match,1].sum()
                np.testing.assert_allclose(row['atl_kg'],target,rtol=1.e-10)
            yield row


if __name__=='__main__':
    ns = list(map(int,sys.argv[1:])) or [48,64]
    rows = [r for n in ns for code in CODES for r in compare(code,n)]
    values = []
    for r in rows:
        extras = r.pop('metrics')
        if extras:
            values.append(dict(**r,**extras))
    save(OUT/'results.csv',values)
    save(OUT/'labels.csv',rows)
    refs = []
    for model in MODELS:
        z,x,y = observed(model)
        refs.append(dict(model=model,**columns(z,x+y)))
    save(OUT/'observed.csv',refs)
