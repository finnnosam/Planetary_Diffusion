"""Account for interior transport on native faces and first passage of passive labels."""
import numpy as np
from numba import njit
from boundary252 import R, save
from flow245 import transport, limited


@njit(cache=True)
def record(out,flux,displaced,sign,left,mid,right,dt):
    slope = limited(left,mid,right)
    donor = mid+slope if flux>0 else mid-slope
    pos = 0 if flux*sign>0 else 1
    out[pos] += abs(flux)*dt
    out[pos+2] += abs(flux)*dt*donor
    # Signed linear attribution under the actual combined upwind donor.
    out[4] += displaced*dt*sign
    out[5] += displaced*dt*sign*donor


@njit(cache=True)
def measure(c,q,extra,dt,box,cuts,radial,sides):
    i0,i1,j0,j1 = box
    z,y,x = q
    for h,k in enumerate(cuts):
        for i in range(i0,i1):
            for j in range(j0,j1):
                v = z[k,i,j]
                u = k-1 if v>0 else k
                record(radial[h],v,extra[0][k,i,j],1,c[u-1,i,j],c[u,i,j],c[u+1,i,j],dt)
    for h in range(len(cuts)-1):
        for k in range(cuts[h],cuts[h+1]):
            for i,sign in ((i0-1,1),(i1-1,-1)):
                for j in range(j0,j1):
                    v = y[k,i,j]
                    u = i if v>0 else i+1
                    record(sides[h],v,extra[1][k,i,j],sign,c[k,u-1,j],c[k,u,j],c[k,u+1,j],dt)
            for j,sign in ((j0-1,1),(j1-1,-1)):
                for i in range(i0,i1):
                    v = x[k,i,j]
                    u = j if v>0 else j+1
                    record(sides[h],v,extra[2][k,i,j],sign,c[k,i,u-1],c[k,i,u],c[k,i,u+1],dt)


@njit(cache=True)
def absorb(a,volume,cut,box,local):
    i0,i1,j0,j1 = box
    bottom = side = left = 0.
    for k in range(cut+1):
        for i in range(a.shape[1]):
            for j in range(a.shape[2]):
                v = a[k,i,j]*volume[k,i,0]
                if k==cut:
                    bottom += v
                elif local and not (i0<=i<i1 and j0<=j<j1):
                    side += v
                else:
                    left += v
                    continue
                a[k,i,j] = 0.
    return bottom,side,left


class Label:
    def __init__(self,g,cut,box,local):
        self.g,self.cut,self.box,self.local = g,cut,box,local
        self.a = np.zeros(g.shape)
        self.paid = self.top = self.side = self.below = self.left = 0.
        self.log = []

    def count(self):
        b,s,self.left = absorb(self.a,self.g.volume,self.cut,self.box,self.local)
        self.below += b
        self.side += s

    def step(self,c,q,dt,src):
        g = self.g
        self.top += sum(transport(self.a,g.volume,q,dt,carrier=c))
        self.a[g.layer] += src*dt/g.volume[g.layer]
        self.paid += src.sum()*dt
        self.count()

    def finish(self,t,total):
        residual = abs(self.paid-self.below-self.side-self.top-self.left)/total
        assert residual<1.e-10
        self.log.append(dict(t=t,face=self.cut,local=int(self.local),paid=self.paid,down=self.below,
                             side=self.side,top=self.top,left=self.left,error=residual))


class Ledger:
    def __init__(self,g,supply):
        self.g,self.supply = g,supply
        lat = 90.-np.degrees((np.arange(g.n)+.5)*g.delta)
        lon = np.degrees(np.arange(2*g.n)*g.delta)-360.
        i = np.flatnonzero((lat>=25)&(lat<50))
        j = np.flatnonzero((lon>=-100)&(lon<-60))
        self.box = i[0],i[-1]+1,j[0],j[-1]+1
        self.inside = np.zeros(g.shape[1:],bool)
        self.inside[np.ix_(i,j)] = True
        self.z = (R-g.faces)/1.e3
        self.cuts = np.abs(self.z[:,None]-[700,1000,1700,2500]).argmin(0)
        assert self.cuts[0]>g.layer
        self.labels = [Label(g,k,self.box,local) for k in self.cuts[1:3] for local in [False,True]]
        self.rows = []

    def storage(self,c):
        i,h,j,l = self.box
        profile = (c[:,i:h,j:l]*self.g.volume[:,i:h]).sum((1,2))
        return np.array([profile[a:b].sum() for a,b in zip(self.cuts,self.cuts[1:])])

    def start(self,t,c,src):
        self.t = t
        self.initial = self.storage(c)
        self.diff = np.zeros(3)
        self.vertical = np.zeros((4,6))
        self.horizontal = np.zeros((3,6))
        self.local = self.inside*src

    def step(self,c,q,extra,dt,src):
        measure(c,q,extra,dt,self.box,self.cuts,self.vertical,self.horizontal)
        for a in self.labels:
            if a.paid or src.any():
                a.step(c,q,dt,self.local if a.local else src)

    def diffuse(self,c,dt):
        g = self.g
        before = self.storage(c)
        g.conduct(c,dt)
        self.diff += self.storage(c)-before
        # Absorb immediately after each nearest-neighbour exchange, so a
        # crossing and a return in one year cannot cancel each other.
        n = max(1,int(np.ceil(dt*g.rate/.9)))
        for a in self.labels:
            if a.paid:
                for _ in range(n):
                    g.conduct(a.a,dt/n)
                    a.count()

    def finish(self,c):
        for a in self.labels:
            a.finish(self.t,self.supply)
        final = self.storage(c)
        for k,s in enumerate(self.horizontal):
            u,b = self.vertical[k:k+2]
            fields = {}
            for prefix,values in [('top',u),('base',b),('side',s)]:
                fields.update({prefix+'_'+key:v for key,v in zip(
                    ('vin','vout','in','out','dv','dm'),values,strict=True)})
            for h,key in [(0,'volume'),(2,'thermal')]:
                flow = u-b+s
                change = final[k]-self.initial[k]-self.diff[k] if h else 0.
                scale = max(1.,(u+b+s)[h:h+2].sum())
                fields[key] = abs(flow[h]-flow[h+1]-change)/scale
                assert fields[key]<1.e-10,(key,self.t,k,fields[key])
            self.rows.append(dict(t=self.t,band=k,lo=self.z[self.cuts[k]],hi=self.z[self.cuts[k+1]],
                                  initial=self.initial[k],final=final[k],diff=self.diff[k],**fields))

    def save(self,dest):
        save(dest/'budget.csv',self.rows)
        save(dest/'passage.csv',[row for a in self.labels for row in a.log])
