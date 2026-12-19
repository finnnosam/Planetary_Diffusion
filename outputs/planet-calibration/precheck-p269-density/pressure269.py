"""Conditional geoid responses for pass 269. Keep thermal and pressure mass separate."""
from base269 import np,mf,Study,R,J,D,OUT,prod,rms,save,CODES,file,read,supply
from mass269 import C,solve,matrix,PROFILES,Mass
from pulse264 import FACTOR,YEAR
from wall262 import UNIT


def field(l,at,source):
    a = at[:,None]
    q = source[None,:]
    scale = 4*np.pi*mf.GRAV_CONST/((2*l+1)*mf.G)
    return scale*q*np.where(a>=q,(q/a)**(l+1),(a/q)**l)


def pressure(k,l,b,r,y,count):
    """Sheet densities for GL integration of b p/(rg). Split at every jump."""
    t,w = np.polynomial.legendre.leggauss(count)
    dr = np.diff(r)[:,None]*.5
    q = r[:-1,None]+dr*(1+t)
    e = k.eta[np.searchsorted(k.tops,r[1:])]/mf.ETA0
    val,vec = np.linalg.eig(np.array([matrix(l,m,b) for m in e]))
    pressure_row = np.stack([-4*e*(1-b/3),2*e*l*(l+1),-np.ones_like(e),np.zeros_like(e)],axis=1)
    row = np.einsum('ij,ijk->ik',pressure_row,vec)
    mode = row[:,None,:]*np.exp(val[:,None,:]*np.log(q/r[:-1,None])[:,:,None])
    p = mode@(np.linalg.inv(vec)@y[:-1])
    dp = (b*mf.ETA0*dr*w/(mf.G*q**2))[:,:,None]*p
    assert abs(dp.imag).max()<1.e-10
    return q.ravel(),(dr*w).ravel(),dp.real.reshape(-1,len(k.r))


def gravity(k,l,b,r,y,kh,kc,count):
    q,dr,dp = pressure(k,l,b,r,y,count)
    nodes = np.r_[R,C,q]
    a = field(l,nodes,nodes)
    n = field(l,nodes,k.r)+a@np.vstack([kh,kc,dp])
    # Keep both interface contrasts fixed to isolate interior feedback.
    # The continuous background is normalised to 5560 kg/m³ at the core.
    feedback = np.r_[3300.,mf.RHO_CORE_JUMP,b*5560*(q/C)**(-b)*dr/q]
    full = np.linalg.solve(np.eye(len(nodes))-a*feedback,n)
    return n[0],full[0],a[0,2:]@dp


class Kernels:
    def __init__(self,k,label):
        b = PROFILES[label]
        self.kh,self.bare,self.full,self.dp = [np.zeros_like(k.KH) for _ in range(4)]
        v = R-2700.e3
        self.error = 0.
        for l in range(1,32):
            r,_,y = solve(k,l,b,[v])
            kh = -y[-1,2]*mf.ETA0/R/mf.G
            kc = y[0,2]*mf.ETA0/C/mf.G
            self.kh[l] = kh
            if l==2:
                self.flow = FACTOR*YEAR*y[np.searchsorted(r,v),1]
            if 2<=l<=8:
                low = gravity(k,l,b,r,y,kh,kc,4)
                high = gravity(k,l,b,r,y,kh,kc,8)
                self.error = max(self.error,np.max(abs(low[1]-high[1])))
                np.testing.assert_allclose(low[1],high[1],atol=1.e-11,rtol=0.)
                np.testing.assert_allclose(low[0],high[0],atol=1.e-13)
                self.bare[l],self.full[l],self.dp[l] = high
        if not b:
            for actual,expected in [(self.kh,k.KH),(self.bare,k.geoid_kernels()[0]),
                                    (self.full,k.geoid_kernels(True,3300.)[0])]:
                np.testing.assert_allclose(actual[2:9],expected[2:9],atol=1.e-11)
        print(label,'max feedback change 4 to 8',self.error,flush=True)


def fit(n,o):
    return 1-prod(n-o,n-o)/prod(o,o)


def measure(s,x,k,meta,rows,detail):
    stack = k.bare[D].T*x
    a = stack.sum(0)
    b = (k.full[D].T*x).sum(0)
    dp = (k.dp[D].T*x).sum(0)
    h = (k.kh[D].T*x).sum(0)/3300.
    flow = k.flow@x[:,J].real
    row = dict(**meta,flow=flow,whole=rms(h,1,31),long=rms(h,1,3),geoid=rms(a),
               zonal=a[J].real/np.sqrt(4*np.pi),pressure=rms(dp),feedback=rms(b-a))
    for name,o in s.refs.items():
        row.update({name:fit(a,o),name+'Full':fit(b,o),name+'NoP':fit(a-dp,o),
                    name+'Cos':prod(a,o)/(rms(a)*rms(o)),name+'Ratio':rms(a)/rms(o)})
    rows.append(row)
    if meta['path']=='uniform' and meta['kernel']=='uniform':
        for key,v in s.score(x).items():
            np.testing.assert_allclose(row[key],v,atol=1.e-8)
    if meta['path']!=meta['kernel'] and meta['path']!='seismic':
        return
    change = (k.full-k.bare)[D].T*x
    z = s.g.z/1000
    for name,o in s.refs.items():
        norm = prod(o,o)
        total = np.zeros(2)
        for lo,hi in [(300,650),(650,1350),(1350,1700),(1700,2500),(2500,2891)]:
            take = (z>=lo)&(z<hi)
            for band,mask in [('zonal',np.arange(len(D))==J),('other2',(D==2)&(np.arange(len(D))!=J)),
                              ('3-8',(D>=3)&(D<=8))]:
                n = stack[take].sum(0)*mask
                d = change[take].sum(0)*mask
                scores = np.array([prod(n,2*o-a),prod(d,2*o-a-b)])/norm
                total += scores
                detail.append(dict(**meta,ref=name,depth=lo,band=band,base=scores[0],delta=scores[1],
                                   projection=prod(d,o)/norm,power=prod(d,a+b)/norm,
                                   rms=rms(n),change=rms(d),zonal=n[J].real/np.sqrt(4*np.pi)))
        np.testing.assert_allclose(total,[fit(a,o),fit(b,o)-fit(a,o)],atol=1.e-10)


def history(d,path,g):
    log = read(path.with_suffix('.csv'))
    np.testing.assert_array_equal([float(i['age']) for i in log],np.arange(499,-1,-1))
    np.testing.assert_allclose([float(i['tw']) for i in log],15.,atol=1.e-8,rtol=0.)
    assert max(float(i['error']) for i in log)<1.e-10 and min(float(i['gap']) for i in log)>=0.
    with np.load(path) as f:
        x,ids,live,hm = f['x'],f['ids'],f['live'],f['hm']
        assert len(x)==100 and np.isfinite(x).all()
        np.testing.assert_array_equal(f['radii'],g.r)
        assert len(np.unique(ids))==len(ids) and (live>=0).all() and (live<=1).all() and (hm>=0).all()
        m = d['mass'][ids]
        np.testing.assert_allclose(m.sum()+float(log[-1]['rock_exit']),d['mass'].sum(),rtol=1.e-10)
        np.testing.assert_allclose(m@live-hm.sum()+float(log[-1]['export'])+7500*UNIT,
                                   d['mass'].sum(),rtol=1.e-10)
        hot = g.loads(f['hp'],f['hz'],-hm)
        cold = g.loads(f['pos'],f['z'],m*live)
        np.testing.assert_allclose(x[0],cold+hot,atol=.001,rtol=1.e-7)
    return x


def main():
    s = Study()
    kernels = {name:Kernels(s.g.k,name) for name in PROFILES}
    rows,detail,times,seismic = [],[],[],[]
    for code,x in s.obs.items():
        for label,k in kernels.items():
            measure(s,x,k,dict(code=code,path='seismic',kernel=label),rows,detail)
    shared = {}
    for code in CODES:
        d = supply(code,500)
        for label,b in PROFILES.items():
            path = file(code,'coupled')
            if b:
                path = OUT/label/path.name
            series = history(d,path,Mass(b))
            # Prior to the supply split the two runs have identical forcing.
            if label in shared:
                np.testing.assert_allclose(series[50:],shared[label],atol=.001,rtol=1.e-7)
            else:
                shared[label] = series[50:].copy()
            x = series[0]
            for name,k in kernels.items():
                measure(s,x,k,dict(code=code,path=label,kernel=name),rows,detail)
            k = kernels[label]
            for t in range(0,251,50):
                n = (k.bare[D].T*series[t//5]).sum(0)
                times.append(dict(code=code,path=label,age=t,degree2=rms(n,2,2),model=s.mf0[t]))
            for lo,hi in [(300,650),(650,1700),(1700,2500),(2500,2891)]:
                take = (s.g.z>=lo*1000)&(s.g.z<hi*1000)
                y = x[take].sum(0)/((hi-lo)*1000)
                for ref,p in s.obs.items():
                    z = p[take].sum(0)/((hi-lo)*1000)
                    seismic.append(dict(code=code,path=label,ref=ref,depth=lo,error=rms(y-z),
                        cos=prod(y,z)/(rms(y)*rms(z)),flow=k.flow[take]@x[take,J].real,
                        refFlow=k.flow[take]@p[take,J].real))
    for name,table in [('scores',rows),('detail',detail),('times',times),('seismic',seismic)]:
        save(OUT/(name+'.csv'),table)


if __name__=='__main__':
    main()
