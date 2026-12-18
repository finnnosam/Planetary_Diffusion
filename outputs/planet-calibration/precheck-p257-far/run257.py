"""Archive the solved volume flux and pair transport with and without conduction."""
from pathlib import Path
import numpy as np
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p256-iz'))
from run256 import OUT as PRIOR,Pair,R,L,base,transport,save,read,potential,faces,CODES
from flow245 import mf

OUT = PRIOR.parent/'earth-far-257'
OUT.mkdir(exist_ok=True)


def dest(code,n):
    return OUT/f'{code}-{n}'


def masks(d):
    pair = (d['donor']==902)&(d['host']==101)
    peak = pair&(d['burial']>=100)&(d['burial']<125)
    return np.stack([peak,pair&~peak,~pair])


def run(code,n):
    folder = dest(code,n)
    folder.mkdir(exist_ok=True)
    exp = Pair(code,n,1,L)
    g,e,d = exp.g,exp.e,exp.d
    pick = masks(d)
    c = np.zeros(g.shape)
    # Three nonconducting labels and two conducting labels. The
    # remainder of the conducting field is determined by subtraction.
    a = np.zeros((5,*g.shape))
    balance = np.zeros(5)
    paid = lost = 0.
    log,flow,volumes = [],[],[]
    for t in range(249,-1,-1):
        x = g.thermal(c,L)+g.incoming(e,t+1,L)
        sheet = (g.p.interface_load[mf.alm_l(L)].T*x).sum(0)
        p = potential(g,np.vstack((x,sheet)))
        flow.append(p)
        q = faces(g,p)
        vol,heat = base.injection(g,e,t,1.)
        volumes.append(vol)
        for v,w in zip(q,exp.ex.flux(vol)):
            v += w
        cfl,err = base.check(q,g.volume,g.layer,vol)
        sub = max(1,int(np.ceil(cfl/.45)))
        h = 1./sub
        src = np.zeros((3,*heat.shape))
        for s,m in zip(src,pick,strict=True):
            j = m&(e.enter>=t)&(e.enter<t+1)
            np.add.at(s,tuple(v[j] for v in e.bins),d['mass'][j])
        np.testing.assert_allclose(src.sum(0),heat,rtol=1.e-12)
        paid += heat.sum()
        for _ in range(sub):
            for k,b in enumerate(a):
                balance[k] -= sum(transport(b,g.volume,q,h,carrier=c))
                b[g.layer] += src[k%3]*h/g.volume[g.layer]
                balance[k] += src[k%3].sum()*h
            lost += sum(transport(c,g.volume,q,h))
            c[g.layer] += heat*h/g.volume[g.layer]
        g.conduct(c,1.)
        for b in a[3:]:
            g.conduct(b,1.)
        err = max(err,abs((c*g.volume).sum()+lost-paid)/max(1.,paid),
                  abs((a*g.volume).sum((1,2,3))-balance).max()/max(1.,paid))
        assert err<1.e-10 and a.min()>=0 and (a[3]+a[4]-c).max()<1.e-10
        log.append(dict(t=t,err=err,paid=paid,lost=lost))
        if t%50==0:
            print(code,n,t,err,flush=True)
    with np.load(PRIOR/(code+('-control' if n==48 else '-fine'))/'final.npz') as f:
        np.testing.assert_array_equal(c,f['c'])
    if n==48:
        np.testing.assert_allclose((a[3]+a[4])*g.volume,np.load(PRIOR/f'{code}-atlantic/pair.npy'),
                                   rtol=1.e-10,atol=1.e-8)
    keep = e.enter>=0
    np.savez(folder/'source.npz',enter=e.enter[keep],cross=e.cross[keep],
             **{k:d[k][keep] for k in ('donor','host','burial','pos','mass','age','speed')})
    np.savez(folder/'flow.npz',p=flow[::-1],vol=volumes[::-1])
    np.savez(folder/'thermal.npz',normal=np.stack([a[3],a[4],c-(a[3]+a[4])]),dry=a[:3])
    save(folder/'checks.csv',log)


if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]))
