"""Replay exactly the dated slab payments. The thermal field is an excess per volume."""
import sys
import numpy as np
from exchange245 import Exchange, injection
from flow245 import (OUT, PATHS, R, SEC, B, mf, RADII, FACTORS, DIP, data, Shell,
                     check, transport, response, metrics, compare_depth, save)


class Events:
    def __init__(self,name,events=None):
        self.d = data(name) if events is None else events
        self.clocks()

    def clocks(self):
        d = self.d
        self.confirm = d.get('confirmation',d['burial'])
        self.rate = d['speed']*1e3*np.sin(DIP)
        self.when = d['burial']-660/self.rate
        self.enter = np.minimum(self.when,self.confirm-1)
        self.total = d['mass'].sum()

    def upper(self,t):
        d = self.d
        u = d['burial']-t
        j = (self.confirm>t)&(self.when<t)&(self.rate*u>=300)
        h = self.rate[j]*u[j]
        a = (h*1000/np.tan(DIP)/R)[:,None]
        p = np.cos(a)*d['pos'][j]+np.sin(a)*d['direction'][j]
        return p,((h-300)//50).astype(int),d['mass'][j]

    def add(self,t,dt,g,c):
        j = (self.enter>=t)&(self.enter<t+dt)
        i,k = self.bins
        a = self.d['mass'][j]
        np.add.at(c[g.layer],(i[j],k[j]),a/g.volume[g.layer,i[j],0])
        return a.sum()


def vertical(g):
    # Fixed radial motion only, for quantifying numerical diffusion.
    z = np.broadcast_to((g.faces**2*12000)[:,None,None]*g.area,
                        (len(g.faces),g.n,2*g.n)).copy()
    return z,np.zeros(g.shape),np.zeros(g.shape)


def moments(g,e,c,t,l,mode):
    p,j,m = e.upper(t)
    x,raw = g.loads(c*g.volume,l)
    i,k = g.bin(p)
    np.add.at(raw,(j,i,k),m)
    for layer in range(8):
        a = j==layer
        x[layer] += mf.point_alm(p[a],m[a]*FACTORS[layer]/RADII[layer]**2,l)
    s = g.sheet(x,raw,mode,l)
    return x,s


def replay(name,mode,n=48,refine=1,steps=1,limit=8,*,coupled=None,labels=None):
    OUT.mkdir(exist_ok=True)
    key = f'{name}-{mode}-{n}-{refine}-{steps}-{limit}'
    g = Shell(n,refine,limit)
    e = Events(name) if coupled is None else coupled
    exchange = Exchange(g) if mode.startswith('volume') else None
    mode = mode.removeprefix('volume')
    max_c = np.max(e.d['mass']/e.d['area']/95000)
    displaced = injected = 0.
    e.bins = g.bin(e.d['cross'])
    c = np.zeros(g.shape)
    supplied = top = bottom = 0.
    rows = []
    dt = 1./steps
    if mode=='vertical' and exchange:
        raise ValueError('The radial diffusion control has no volume exchange')
    fixed = vertical(g) if mode=='vertical' else None
    flow_err = cell_err = return_err = 0.
    for step in range(250*steps):
        start = 250-step*dt
        t = start-dt
        if fixed is None:
            x,s = moments(g,e,c,start,limit,mode)
            q = g.flux(x,s)
            cfl,defect = check(q,g.volume)
            net = np.max(abs(q[0].sum((1,2))))/max(1.,abs(q[0]).sum((1,2)).max())
            assert max(net,defect)<1.e-10
            flow_err = max(flow_err,net,defect)
            if exchange:
                vol,heat = injection(g,e,t,dt)
                if vol.any():
                    extra = exchange.flux(vol)
                    displaced -= extra[0][0].sum()*dt
                    injected += vol.sum()*dt
                    return_err = max(return_err,abs(extra[0][0].sum()+vol.sum())/vol.sum())
                    for v,w in zip(q,extra):
                        v += w
                    cfl,defect = check(q,g.volume,g.layer,vol)
                    cell_err = max(cell_err,defect)
                    assert max(cell_err,return_err)<1.e-10
        else:
            q = fixed
            cfl,defect,net = .3*refine,0.,0.
        sub = max(1,int(np.ceil(dt*cfl/.45)))
        if sub>500:
            raise ValueError((t,cfl,sub))
        if labels is not None:
            labels.step(g,e,t,dt)
        for _ in range(sub):
            if labels is not None:
                labels.move(g,c,q,dt/sub)
            a,b = transport(c,g.volume,q,dt/sub)
            if exchange:
                c[g.layer] += heat*(dt/sub)/g.volume[g.layer]
            top += a
            bottom += b
        supplied += heat.sum()*dt if exchange else e.add(t,dt,g,c)
        if (step+1)%steps==0:
            mass = (c*g.volume).sum((1,2))
            error = abs(mass.sum()+top+bottom-supplied)/max(supplied,1.)
            assert c.min()>=0. and error<1e-10
            assert not exchange or c.max()<=max_c*(1+1.e-10)
            k,j,l = np.unravel_index(c.argmax(),c.shape)
            i = np.argmin(abs(g.faces-(R-1700e3)))
            f = q[0][i]
            rows.append(dict(t=t,supplied=supplied,upper_exit=top,lower_exit=bottom,
                             error=error,volume_error=defect,net=net,sub=sub,cfl=cfl,
                             above=mass[:g.layer].sum(),deep=mass[i:].sum(),peak=c.max(),
                             down=f[f>0].sum(),up=-f[f<0].sum(),flow_err=flow_err,cell_err=cell_err,
                             displaced=displaced,injected=injected,return_err=return_err,max_c=max_c,
                             peak_lon=(l*180/g.n+180)%360-180,peak_lat=90-(j+.5)*180/g.n,
                             peak_depth=(R-(g.faces[k]+g.faces[k+1])/2)/1e3))
            if t%25==0:
                print(key,t,'sub',sub,'cfl',round(cfl,3),'max',round(c.max(),2),
                      'deep',round(mass[i:].sum()/1e21,3),flush=True)
            if coupled is not None and t<=42:
                yield t,g,c,rows[-1]
                max_c = np.max(e.d['mass']/e.d['area']/95000)
    if labels is not None:
        labels.finish(g,c,key)
        return
    if coupled is not None:
        return
    np.testing.assert_allclose(supplied,e.d['mass'][e.enter>=0].sum(),rtol=1.e-12)
    x,s = moments(g,e,c,0,31,'partial' if fixed else mode)
    n1,h = response(x,s)
    np.savez(OUT/(key+'.npz'),x=x,s=s,mass=(c*g.volume).sum((1,2)),faces=g.faces)
    save(OUT/(key+'.csv'),rows)
    info = metrics(n1,h)
    print(key,*(round(info[k],4) for k in ('chambat_VR','nakiboglu_VR','rms','long_m','ocean_correlation')))


if __name__=='__main__':
    list(replay(*sys.argv[1:3],*map(int,sys.argv[3:])))
