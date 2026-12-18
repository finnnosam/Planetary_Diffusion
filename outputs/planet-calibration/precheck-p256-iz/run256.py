"""Earth replays with a logged decomposition of the actual per-step volume flux."""
import sys
from copy import copy
from pathlib import Path
import numpy as np
import ducc0
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p255-resolution'))
from run255 import Pair, folder, OUT as PRIOR, CODES, save, read, R, base, transport
from flow245 import mf, synth
from profiles247 import score
from region255 import image,center,B,XYZ

OUT = PRIOR.parent/'earth-iz-256'
OUT.mkdir(exist_ok=True)
MODES = ('control','rotate','foot','both','fine','radial')
SPLIT = ('split','splitfine')
L = 24
DEPTHS = (1700,2100,2500)


def turn(x):
    return x[..., [2,1,0]]*np.array([1.,1.,-1.])


def restore(a,rotate,l=31):
    return ducc0.sht.rotate_alm(a,l,0.,-np.pi/2,0.) if rotate else a


def cap(l):
    # Uniform cap of diameter one 95 km lithosphere thickness.
    nodes,w = np.polynomial.legendre.leggauss(18)
    mu = 1-(1-nodes)*.5*(1-np.cos(47500./(R-660000.)))
    return (w@np.polynomial.legendre.legvander(mu,l)/2)[mf.alm_l(l)]


def footprint(x):
    # Four equal-area annuli with eight samples around each.
    u = np.cross(x,[0.,0.,1.])
    u /= np.linalg.norm(u,axis=1)[:,None]
    v = np.cross(x,u)
    for i in range(4):
        c = 1.-(i+.5)/4*(1-np.cos(47500./(R-660000.)))
        s = np.sqrt(1-c*c)
        for j in range(8):
            a = (j+.5*(i%2))*np.pi/4
            yield c*x+s*(np.cos(a)*u+np.sin(a)*v)


def sources(g,e,t,young,wide,rotate):
    take = np.flatnonzero((e.enter>=t)&(e.enter<t+1))
    p = e.cross[take]
    mass = e.d['mass'][take]
    loads = np.stack([e.d['area'][take]*95000.,mass,mass*young[take]])
    out = np.zeros((3,*g.shape[1:]))
    for x in (footprint(p) if wide else (p,)):
        ij = g.bin(turn(x) if rotate else x)
        for a,w in zip(out,loads):
            np.add.at(a,ij,w)
    if wide:
        out /= 32.
    np.testing.assert_allclose(out.sum((1,2)),loads.sum(1),rtol=1.e-12)
    return out


def potential(g,x):
    return np.einsum('ijk,kj->ij',g.k,x)


def faces(g,p):
    return g.faces_from_potential(np.stack([synth(a,g.n,g.limit) for a in p]))


def injection_layers(g,ex,z,split):
    if not split:
        return [(g.layer,1.,ex)]
    i = np.searchsorted(z,660.)
    w = (660.-z[i-1])/(z[i]-z[i-1])
    layers = []
    for k,a in ((i-1,1-w),(i,w)):
        shell = copy(g)
        shell.layer = k
        layers.append((k,a,base.Exchange(shell)))
    np.testing.assert_allclose([sum(a for k,a,e in layers),sum(z[k]*a for k,a,e in layers)],
                               [1.,660.],rtol=1.e-12)
    return layers


def run(code,mode):
    assert mode in MODES+SPLIT
    n = 64 if mode=='fine' else 48
    rotate,wide = mode in ('rotate','both'),mode in ('foot','both')
    dest = OUT/f'{code}-{mode}'
    dest.mkdir(exist_ok=True)
    refine = 2 if mode in ('radial','splitfine') else 1
    exp = Pair(code,n,refine,L)
    g,e,d = exp.g,exp.e,exp.d
    young = (d['donor']==926)&(d['burial']<100)
    c = np.zeros(g.shape)
    a = np.zeros_like(c)
    paid = lost = admitted = export = 0.
    log,parts,volumes = [],[],[]
    z = (R-g.r[:-8])/1000
    layers = injection_layers(g,exp.ex,z,mode in SPLIT)
    def pending(t,l):
        b = g.incoming(e,t,l)
        if wide:
            b *= cap(l)
        if rotate:
            v = ducc0.sht.rotate_alm(b,l,0.,np.pi/2,0.)
            np.testing.assert_allclose(restore(v,True,l),b,atol=1.e-8)
            return v
        return b
    for t in range(249,-1,-1):
        f = g.thermal(c,L)
        upper = pending(t+1,L)
        x = f+upper
        sheet = exp.laws['P'].evaluate(e,c,x,t+1,L)
        p = potential(g,np.vstack((x,sheet)))
        vol,heat,tag = sources(g,e,t,young,wide,rotate)
        if t<100 and mode not in SPLIT:
            own = g.thermal(a,L)
            terms = [potential(g,np.vstack((b,np.zeros_like(sheet)))) for b in (own,upper)]
            terms.append(g.k[:,:,-1]*sheet)
            parts.append(np.stack([p,*terms]))
            volumes.append(vol)
        q = faces(g,p)
        for k,w,ex in layers:
            for u,v in zip(q,ex.flux(vol*w)):
                u += v
        if mode in SPLIT:
            cfl,_ = base.check(q,g.volume)
            down,south,east = q
            residual = np.diff(down,axis=0)+south-np.roll(south,1,axis=1)+east-np.roll(east,1,axis=2)
            for k,w,ex in layers:
                residual[k] -= w*vol
            err = abs(residual).max()/max(1.,*(abs(u).max() for u in q))
        else:
            cfl,err = base.check(q,g.volume,g.layer,vol)
        err = max(err,abs(q[0][0].sum()+vol.sum())/max(1.,abs(q[0][0]).sum(),vol.sum()))
        sub = max(1,int(np.ceil(cfl/.45)))
        h = 1./sub
        admitted += tag.sum()
        paid += heat.sum()
        for _ in range(sub):
            if admitted:
                lost += sum(transport(a,g.volume,q,h,carrier=c))
                for k,w,ex in layers:
                    a[k] += tag*(w*h)/g.volume[k]
            export += sum(transport(c,g.volume,q,h))
            for k,w,ex in layers:
                c[k] += heat*(w*h)/g.volume[k]
        g.conduct(c,1.)
        if admitted:
            g.conduct(a,1.)
        profile = (a*g.volume).sum((1,2))
        err = max(err,abs(profile.sum()+lost-admitted)/max(1.,admitted),
                  abs((c*g.volume).sum()+export-paid)/max(1.,paid))
        assert max(err,(a-c).max())<1.e-10 and min(a.min(),c.min())>=0.
        log.append(dict(t=t,sub=sub,error=err,paid=paid,admitted=admitted,lost=lost,
                        depth=profile@z/max(1.,profile.sum()),
                        **{f'z{k}':profile[z>=k].sum()/max(1.,admitted) for k in DEPTHS}))
        if t%50==0:
            print(dest.name,t,sub,flush=True)
    np.testing.assert_allclose([paid,admitted],[d['mass'][e.enter>=0].sum(),
                               d['mass'][young&(e.enter>=0)].sum()],rtol=1.e-12)
    full = restore(g.thermal(c,31)+pending(0,31),rotate)
    label = restore(g.thermal(a,31),rotate)
    if not rotate and not wide and mode not in SPLIT:
        ref = folder(code,'PPP',n,refine,L)
        if refine==1:
            with np.load(ref/'final.npz') as data:
                np.testing.assert_array_equal(full,data['x'])
        if n==48 and refine==1:
            with np.load(ref/'young.npz') as data:
                np.testing.assert_allclose(label[:-8],data['0_74']+data['75_99'],atol=1.e-8)
    src = (e.enter>=0)&(e.enter<100)&(young|((d['donor']==902)&(d['burial']<100)))
    np.savez(dest/'entry.npz',cross=e.cross[src],enter=e.enter[src],
             **{k:d[k][src] for k in ('mass','donor','host','pos','burial','age','speed')})
    if parts:
        np.savez(dest/'flux.npz',parts=np.stack(parts[::-1]),vol=np.stack(volumes[::-1]))
    save(dest/'checks.csv',log)
    np.savez(dest/'final.npz',full=full,label=label,profile=profile,z=z,
             y=base.endpoint(g,full,'partial'),a=a,c=c)
    print(dest.name,log[-1],flush=True)


if __name__=='__main__':
    run(*sys.argv[1:])
