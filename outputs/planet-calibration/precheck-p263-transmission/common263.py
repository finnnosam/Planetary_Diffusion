"""Compare present loads at native radii on the same Stokes operator."""
from functools import lru_cache
from paths263 import CODES,PRIOR,OUT,np,save,R,mf
from score262 import observed,MODELS,grid,inputs,atl,rms,prod,read
from profiles247 import PROFILES
from planet_tectonics.slab_transport import Interior,YEAR
from budget232 import metrics

D = mf.alm_l(31)
W = np.where(mf.alm_m(31)>0,2.,1.)
BANDS = dict(upper=(300,660),middle=(660,1700),deep=(1700,2500),base=(2500,2891),
             shallow=(660,1000),lower=(1000,1700),all=(300,2891))
KEYS = (*CODES,*MODELS)
SCALES = {'long':(D>=2)&(D<=8),'full':D>0}
BOXES = dict(america=(-120,-60,30,60),carib=(-120,-60,0,30),atl=(-60,0,0,30))


def path(code,mode='limited',law='open'):
    return PRIOR/f'{code}-{mode}-262-9-1-2048-{law}.npz'


def in_box(p,bounds):
    lon = np.rad2deg(np.arctan2(p[:,1],p[:,0]))
    lat = np.rad2deg(np.arcsin(p[:,2].clip(-1,1)))
    w,e,s,n = bounds
    return (lon>=w)&(lon<e)&(lat>=s)&(lat<n)


def native(key):
    if key in MODELS:
        z,a,b = observed(key)
        edges = np.r_[300,(z[:-1]+z[1:])/2,2891]
        return z,edges,a+b
    with np.load(path(key)) as f:
        z = (R-f['radii'])/1000
        x = f['x'][0]
    return z,np.r_[np.arange(300,2800,50),np.linspace(2800,2891,10)],x


class Compare:
    def __init__(self,profile='sh08',law='open'):
        self.g = grid(9,'open')
        self.data = {k:native(k) for k in KEYS}
        self.z = np.unique(np.concatenate([v[0] for v in self.data.values()]))
        self.k = mf.FlowKernels(R,R-self.z*1000,*PROFILES[profile],31,interface=law)
        self.op = Interior(self.k)
        self.j = np.searchsorted(self.z,(R-self.g.r)/1.e3)
        self.at = np.flatnonzero(self.z==2700)[0]

    def expand(self,z,x):
        out = np.zeros((len(self.z),len(D)),complex)
        j = np.searchsorted(self.z,z)
        np.testing.assert_array_equal(self.z[j],z)
        out[j] = x
        return out

    @lru_cache(None)
    def load(self,key,band='all',rule='center'):
        z,edges,x = self.data[key]
        lo,hi = BANDS[band]
        if rule=='center':
            share = (z>=lo)&(z<hi)
        else:
            assert rule=='split'
            share = np.maximum(0.,np.minimum(hi,edges[1:])-np.maximum(lo,edges[:-1]))/np.diff(edges)
        return self.expand(z,x*share[:,None])

    @lru_cache(None)
    def coeff(self,key,band='all',rule='center'):
        return self.op.coefficients(self.load(key,band,rule))

    def check(self):
        for key in KEYS:
            x = self.load(key)
            for rule in ('center','split'):
                np.testing.assert_allclose(sum(self.load(key,b,rule) for b in list(BANDS)[:4]),x,atol=1.e-8)
            z,_,a = self.data[key]
            k = mf.FlowKernels(R,R-z*1e3,*PROFILES['sh08'],31)
            np.testing.assert_allclose(k.geoid(a),self.k.geoid(x),atol=1.e-7)
            np.testing.assert_allclose(Interior(k).coefficients(a),self.coeff(key)[np.searchsorted(self.z,z)],
                                       atol=1.e-10,rtol=1.e-8)


def points(n=180):
    lat,lon = np.meshgrid(np.arange(n)*np.pi/n+.5*np.pi/n-np.pi/2,
                          (np.arange(n*2)+.5)*np.pi/n-np.pi,indexing='ij')
    p = np.stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)],axis=-1)
    return p.reshape(-1,3),np.cos(lat).ravel()


def compare(c):
    p,w = points(90)
    south,east = mf._tangent_basis(mf.fields.node_loc(p))
    boxes = dict(world=np.ones(len(w),bool),**{k:in_box(p,v) for k,v in BOXES.items()})
    rows,match,gravity = [],[],[]
    for rule in ('center','split'):
        for band in BANDS:
            for scale,mask in SCALES.items():
                fields = {}
                for key in KEYS:
                    a = c.load(key,band,rule).sum(0)*mask/1.e6
                    b = c.coeff(key,band,rule)[c.at,1]*mask*1.e3
                    col = mf.synthesis(a,31,p)
                    v = mf.gradient(b,31,p)
                    fields[key] = col,v
                    for place,use in boxes.items():
                        def mean(x):
                            return np.average(x[use],weights=w[use])
                        rows.append(dict(rule=rule,band=band,scale=scale,key=key,place=place,
                                         col=mean(col),mass=np.sqrt(mean(col**2)),speed=np.sqrt(mean((v*v).sum(1))),
                                         east=mean((v*east).sum(1)),north=-mean((v*south).sum(1))))
                for key in KEYS:
                    for ref in MODELS:
                        for place,use in boxes.items():
                            row = dict(rule=rule,band=band,scale=scale,key=key,ref=ref,place=place)
                            for name,xx,yy in zip(('load','flow'),fields[key],fields[ref]):
                                x,y = xx[use].reshape(use.sum(),-1),yy[use].reshape(use.sum(),-1)
                                def dot(a,b):
                                    return np.average((a*b).sum(1),weights=w[use])
                                row[name+'_cos'] = dot(x,y)/np.sqrt(dot(x,x)*dot(y,y))
                                row[name+'_error'] = np.sqrt(dot(x-y,x-y))
                            match.append(row)
            for code in CODES:
                for key in KEYS:
                    x = c.load(code)+c.load(key,band,rule)-c.load(code,band,rule)
                    h = c.k.surface(x)[0]/3300
                    gravity.append(dict(rule=rule,band=band,code=code,key=key,**metrics(c.k.geoid(x),h)))
    for name,values in dict(regions=rows,agreement=match,gravity=gravity).items():
        save(OUT/(name+'.csv'),values)


if __name__=='__main__':
    c = Compare()
    c.check()
    compare(c)
