"""Independent analytic zonal coefficient and rotation-invariant degree-two test."""
from common263 import CODES,MODELS,PRIOR,Compare,OUT,inputs,np,mf,save,grid,prod,rms,D
from parcels244 import transport
from budget232 import geoids

I = mf.alm_index(2,0,31)
NORM = np.sqrt(4*np.pi)


def tensor(n):
    # Write the degree-two geoid as u.T Q u on the unit sphere.
    p = np.array([[1.,0,0],[0,1,0],[0,0,1],[1,1,0],[0,1,1],[1,0,1]])
    y = mf.synthesis(n*(D==2),31,p/np.linalg.norm(p,axis=1)[:,None])
    a = np.diag(y[:3])
    for value,(i,j) in zip(y[3:],[(0,1),(1,2),(0,2)]):
        a[i,j] = a[j,i] = value-.5*(y[i]+y[j])
    v = np.linalg.eigvalsh(a)
    np.testing.assert_allclose(v.sum(),0,atol=1.e-6)
    np.testing.assert_allclose(2*(v@v)/15,prod(n,n,2,2),atol=1.e-6,rtol=1.e-8)
    return v


def compare(rows,key,n):
    values = tensor(n)
    row = dict(key=key,zonal=n[I].real/NORM,degree2=rms(n,2,2),low=values[0],mid=values[1],high=values[2])
    for label,ref in geoids():
        misfit = rms(n-ref,2,2)
        best = np.linalg.norm(values-tensor(ref))*np.sqrt(2/15)
        assert best<=misfit+1.e-6
        power = prod(ref,ref)
        row[label] = 1-prod(n-ref,n-ref)/power
        row[label+'_loss'] = (n[I].real-ref[I].real)**2/(4*np.pi*power)
        row[label+'_err2'] = misfit
        row[label+'_best2'] = best
        row[label+'_gain'] = (misfit**2-best**2)/power
    rows.append(row)


def analyze(code,n,rows,pairs):
    g = grid(n,'open')
    d = inputs(code)
    with np.load(PRIOR/f'{code}-limited-262-{n}-{n//9}-2048-open.npz') as f:
        take = (f['maximum']>0)&(f['live']>0)
        p,z,ids,live = [f[k][take] for k in ('pos','z','ids','live')]
        x = f['x'][0]
        hot = g.loads(f['hp'],f['hz'],-f['hm'])
    m = live*d['mass'][ids]
    entry,_ = transport({k:v[ids] for k,v in d.items()})
    rest = x-g.loads(p,z,m)
    current = g.k.geoid(x)
    previous = g.k.geoid(rest+g.loads(entry,z,m))
    name = code+str(n)
    compare(rows,name,current)
    compare(rows,name+'_entry',previous)
    gain = g.k.geoid_kernels()[0][2]
    j = g.index(z)
    factor = m*g.factor[j]/g.r[j]**2*np.minimum(1.,(2891.e3-z)/(.5*g.width))
    def compute(xyz):
        return gain[j]*factor*np.sqrt(5)/(8*np.pi)*(3*xyz[:,2]**2-1)
    a,b = compute(entry),compute(p)
    np.testing.assert_allclose((b-a).sum(),(current[I]-previous[I]).real/NORM,atol=1.e-6)
    np.testing.assert_allclose(b.sum()+g.k.geoid(rest)[I].real/NORM,current[I].real/NORM,atol=1.e-6)
    print(name,'attached, heat, released',*[round(g.k.geoid(v)[I].real/NORM,2) for v in (rest-hot,hot,x-rest)])
    donor,host,t = d['donor'][ids],d['host'][ids],d['burial'][ids]
    groups = dict(all=t>=0,north=entry[:,2]>0,south=entry[:,2]<=0)
    for pair in np.unique(np.stack([donor,host],axis=1),axis=0):
        ix = (donor==pair[0])&(host==pair[1])
        if abs((b-a)[ix].sum())>.05:
            groups['%d-%d'%tuple(pair)] = ix
    for i,tag in enumerate(('upper','middle','deep','base')):
        groups[tag] = np.searchsorted([660.e3,1700.e3,2500.e3],z,side='right')==i
    for tag,mask in groups.items():
        for lo in (-1,0,50,100,150,200):
            ix = mask if lo<0 else mask&(t>=lo)&(t<lo+50)
            if not ix.any():
                continue
            def lat(u):
                return np.average(np.rad2deg(np.arcsin(abs(u[ix,2]).clip(0,1))),weights=m[ix])
            pairs.append(dict(code=code,n=n,group=tag,lo=lo,kg=m[ix].sum(),initial=lat(entry),final=lat(p),
                              entry=a[ix].sum(),actual=b[ix].sum(),change=(b-a)[ix].sum()))


if __name__=='__main__':
    c = Compare()
    rows,pairs = [],[]
    for key,n in geoids():
        compare(rows,key,n)
    for key in MODELS:
        compare(rows,key,c.k.geoid(c.load(key)))
    for code in CODES:
        for n in (9,18):
            analyze(code,n,rows,pairs)
    save(OUT/'degree.csv',rows)
    save(OUT/'zonal.csv',pairs)
