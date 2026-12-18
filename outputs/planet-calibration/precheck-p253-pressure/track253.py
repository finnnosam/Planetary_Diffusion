"""Independently follow early Izanagi material and its final projection."""
import sys
import numpy as np
from run253 import Replay, run
from pressure253 import R, L, save
from trace253 import references, synth, prod, transport
from groups248 import centroid


def masks(d):
    early = (d['burial']>=200)&(d['burial']<225)&(d['donor']==926)
    return {'single':early&(d['host']==380),'group':early&np.isin(d['host'],[380,505,602])}


def angles(w,xyz):
    return centroid(np.einsum('ij,ijk->k',w,xyz))


def basis(g):
    a = []
    for model,kind,b in references():
        if kind=='signed':
            u = synth(np.where(L==4,b,0j),g.n,31)
            u -= (u*g.area).sum()/(4*np.pi)
            a.append(u/(4*np.pi*prod(b,b,4,4)))
    return np.stack(a)


class Watch:
    def __init__(self,g,e):
        self.g,self.e = g,e
        self.z = (R-g.r[:-8])/1.e3
        self.deep = (self.z>=1700)&(self.z<2500)
        self.gain = g.p.geoid_kernels()[0][4,:-8]*g.factor[:-8]
        self.basis = basis(g)
        lon,theta = np.meshgrid(np.arange(g.n*2)*g.delta,(np.arange(g.n)+.5)*g.delta)
        self.xyz = np.stack([np.sin(theta)*np.cos(lon),np.sin(theta)*np.sin(lon),np.cos(theta)],axis=2)
        self.groups = masks(e.d)
        self.tags = np.zeros((2,*g.shape))
        self.lost = np.zeros(2)
        self.paid = np.zeros(2)
        self.rows = []

    def start(self,t,c,src):
        self.t = t
        e = self.e
        self.src = np.zeros_like(self.tags[:,0])
        for i,m in enumerate(self.groups.values()):
            j = m&(e.enter>=t)&(e.enter<t+1)
            np.add.at(self.src[i],tuple(v[j] for v in e.bins),e.d['mass'][j])
            self.paid[i] += self.src[i].sum()

    def step(self,c,q,extra,h,src):
        g = self.g
        for i,a in enumerate(self.tags):
            if self.paid[i]:
                self.lost[i] += sum(transport(a,g.volume,q,h,carrier=c))
                a[g.layer] += self.src[i]*h/g.volume[g.layer]

    def diffuse(self,c,dt):
        self.g.conduct(c,dt)
        for i,a in enumerate(self.tags):
            if self.paid[i]:
                self.g.conduct(a,dt)

    def finish(self,c):
        for i,key in enumerate(self.groups):
            if not self.paid[i]:
                continue
            a = self.tags[i]
            assert (a-c).max()<1.e-10 and a.min()>=0.
            m = a*self.g.volume
            profile = m.sum((1,2))
            deep = m[self.deep].sum(0)
            kg = deep.sum()
            err = abs(m.sum()+self.lost[i]-self.paid[i])/self.paid[i]
            assert err<1.e-10
            lon,lat = angles(m.sum(0),self.xyz)
            dl,dt = angles(deep,self.xyz) if kg else (np.nan,np.nan)
            weighted = np.einsum('k,kij->ij',self.gain*self.deep,m)
            x,y = np.einsum('lij,ij->l',self.basis,weighted)
            u,v = np.einsum('lij,ij->l',self.basis,deep)
            self.rows.append(dict(group=key,t=self.t,paid=self.paid[i],lost=self.lost[i],err=err,
                depth=profile@self.z/m.sum(),lon=lon,lat=lat,dlon=dl,dlat=dt,deep=kg,
                base=profile[self.z>=2500].sum(),mid=profile[(self.z>=1000)&(self.z<1700)].sum(),
                smean2=x,s40rts=y,gain=weighted.sum()/kg if kg else 0.,u=u,v=v))

    def save(self,dest):
        with np.load(dest/'trench.npz') as f:
            for i,(key,m) in enumerate(self.groups.items()):
                row = self.rows[-2+i]
                assert row['t']==0 and row['group']==key
                np.testing.assert_allclose(f['ans'][m].sum(0),
                    [row[k] for k in ('deep','smean2','s40rts','mid','base')],rtol=1.e-9,atol=1.e-12)
        save(dest/'track.csv',self.rows)
        np.savez(dest/'tags.npz',tags=self.tags)


class Trial(Replay):
    audit = True
    ledger = staticmethod(Watch)


if __name__=='__main__':
    run(sys.argv[1],sys.argv[2],int(sys.argv[3]),detail=True,experiment=Trial(False))
