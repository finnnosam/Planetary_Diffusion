"""How the old cold signal changes after 250 Ma, and where it ends up today."""
from itertools import permutations
from audit265 import Audit,GROUPS,OUT,CODES,MODELS,supply,file,np,save,J,EDGES
from pulse264 import D,mf,prod,rms
from sites263 import sample
from wall262 import LIMIT


def initial(code):
    # Each single-coordinate intervention recorded the other coordinate unchanged.
    with np.load(OUT/'angles'/(code+'-initial.npz')) as a, np.load(OUT/'radius'/(code+'-initial.npz')) as b:
        for k in ('ids','m'):
            np.testing.assert_array_equal(a[k],b[k])
        with np.load(OUT/'both'/(code+'-initial.npz')) as c:
            np.testing.assert_array_equal(c['p'],a['p'])
            np.testing.assert_array_equal(c['z'],b['z'])
        return a['ids'],a['m'],b['p'],a['z']


def trace(a,code,rows,sites,tests):
    g = a.g
    d = supply(code,500)
    with np.load(file(code,500)) as f:
        ids,p,z,live,peak = [f[k] for k in ('ids','pos','z','live','maximum')]
        x = f['x'][0]
        hot = g.loads(f['hp'],f['hz'],-f['hm'])
    m = d['mass'][ids]*live
    old = d['burial'][ids]>=250
    first,m0,p0,z0 = initial(code)
    idx = np.full(len(d['mass']),-1,int)
    idx[ids] = np.arange(len(ids))
    j = idx[first]
    gone = j<0
    m1 = np.where(gone,0.,m[j])
    p1 = np.where(gone[:,None],p0,p[j])
    z1 = np.where(gone,z0,z[j])
    assert np.all(m1<=m0+1.e-10*m0)
    assert np.all(d['burial'][first]>=250)

    def factors(p,z,m):
        k = g.index(z)
        weight = np.minimum(1.,(LIMIT-z)/(.5*g.width))
        parts = np.array([np.sqrt(5/(16*np.pi))*(3*p[:,2]**2-1),
                          a.flow[k]*g.factor[k]/g.r[k]**2*weight,m])
        np.testing.assert_allclose(parts.prod(0).sum(),a.flow@g.loads(p,z,m)[:,J].real,atol=1.e-6)
        return parts

    before,after = factors(p0,z0,m0),factors(p1,z1,m1)
    delta = np.zeros_like(before)
    for order in permutations(range(3)):
        w = before.copy()
        for i in order:
            prior = w.prod(0)
            w[i] = after[i]
            delta[i] += (w.prod(0)-prior)/6
    np.testing.assert_allclose(before.prod(0)+delta.sum(0),after.prod(0),atol=1.e-11)
    masks = dict(all=m0>0,exited=gone,back=(~gone)&(peak[j]>=2500.e3)&(z1<2500.e3),
                 base=(~gone)&(z1>=2500.e3),other=(~gone)&(peak[j]<2500.e3))
    for key,(lo,hi) in dict(upper=(300,650),middle=(650,1700),deep=(1700,2500),bottom=(2500,2891)).items():
        masks['from_'+key] = (z0>=lo*1000)&(z0<hi*1000)
    for name,take in masks.items():
        lat,depth,loss = delta[:,take].sum(1)
        rows.append(dict(code=code,group=name,start=before[:,take].prod(0).sum(),
                         end=after[:,take].prod(0).sum(),lat=lat,depth=depth,survival=loss,
                         initial=m0[take].sum()/1.e21,final=m1[take].sum()/1.e21))
    # Compare surviving deep sites with seismic densities in the same harmonic band.
    take = (z>=650.e3)&(m>0)
    data = {key:sample(key,z[take]*.001,p[take],(D>=2)&(D<=8)) for key in MODELS}
    k = g.index(z[take])
    def sample_shell(y):
        out = np.zeros(len(k))
        for l in np.unique(k):
            b = y[l]*((D>=2)&(D<=8))/(1000*np.diff(EDGES)[l])
            out[k==l] = mf.synthesis(b,31,p[take][k==l])
        return out
    for key,y in a.obs.items():
        data[key+'_common'] = sample_shell(y)
    data['model'] = sample_shell(x)
    def cold(use):
        return g.loads(p[use],z[use],m[use])
    prior = cold(old)
    back = cold(old&(peak>=2500.e3)&(z<2500.e3))
    data['older'] = sample_shell(prior)
    data['remain'] = sample_shell(x-prior)
    np.testing.assert_allclose(data['older']+data['remain'],data['model'],atol=1.e-6)
    deep = (g.z>=1700.e3)&(g.z<2500.e3)
    for key,y in dict(actual=np.zeros_like(x),old=prior,returns=back,other=prior-back,heat=hot).items():
        v = x-y
        v[:,0] = x[:,0]
        b = v[deep].sum(0)
        def corr(ref):
            q = ref[deep].sum(0)
            return prod(q,b)/rms(b)/rms(q)
        tests.append(dict(code=code,uniform=key,**a.score(v),
                          **{name:corr(ref) for name,ref in a.obs.items()}))
    pair = d['donor'][ids]*100000+d['host'][ids]
    groups = dict(old=old,recent=~old,back=old&(peak>=2500.e3),other=old&(peak<2500.e3),
                  **{k:pair==v for k,v in GROUPS.items()})
    for band,lo,hi in [('middle',650,1700),('deep',1700,2500),('base',2500,2891)]:
        for name,group in groups.items():
            use = group&take&(z>=lo*1000)&(z<hi*1000)
            if not use.any():
                continue
            def avg(x):
                return np.average(x,weights=m[use])
            sites.append(dict(code=code,group=name,band=band,kg=m[use].sum(),depth=avg(z[use])*.001,
                         lat=avg(np.rad2deg(np.arcsin(abs(p[use,2]).clip(0,1)))),
                         **{k:avg(v[use[take]]) for k,v in data.items()}))


if __name__=='__main__':
    a = Audit()
    rows,sites,tests = [],[],[]
    for code in CODES:
        trace(a,code,rows,sites,tests)
    save(OUT/'uniform.csv',tests)
    save(OUT/'travel.csv',rows)
    save(OUT/'sites.csv',sites)
