"""Decompose longitude along the actual no-diffusion streamlines."""
import sys
import numpy as np
from numba import njit
from run257 import dest,Pair,L,base,masks,transport,faces,mf,potential,R
from solve257 import split,Young
from paths256 import transit,advance
from path257 import sample
from compare257 import tile

NAMES = ['pair','other','upper','sheet','volume','l1','l2','l3_8','l9_24']
FORCES = ['peak','older','later','rest','upper']
SPLIT = [name+suffix for suffix in ('','_reaction') for name in FORCES]+['volume']


@njit(cache=True)
def integrate(t,q,terms,vol,idx,frac,start,ledger,deep):
    z,y,x = q
    nz,ny,nx = x.shape
    for p in range(len(start)):
        if start[p]<=t:
            continue
        k,i,j = idx[p]
        a,b,c = frac[p]
        left = min(start[p]-t,1.)
        count = 0
        while left>0:
            count += 1
            assert count<2000
            inv = 1./vol[k,i,0]
            za,zb = z[k,i,j],z[k+1,i,j]
            ya,yb = y[k,i-1,j],y[k,i,j]
            xa,xb = x[k,i,j-1],x[k,i,j]
            tz = transit(za,zb,a,inv)
            ty = transit(ya,yb,b,inv)
            tx = transit(xa,xb,c,inv)
            dt = min(left,tz,ty,tx,1.)
            if abs(zb-za)*inv*dt>.5:
                dt = .5/(abs(zb-za)*inv)
            assert dt>=0
            # Exact average of the swept longitude coordinate. Every
            # component is linear in it between the same two faces.
            h = dt*inv
            r = (xb-xa)*h
            fac = (.5+r*(1/6+r*(1/24+r/120)) if abs(r)<1.e-4 else (np.expm1(r)-r)/(r*r))
            u = c+(xa+(xb-xa)*c)*h*fac
            assert -1.e-9<=u<=1.+1.e-9
            for l in range(len(terms)):
                v = terms[l]
                ledger[p,deep[k],l] += ((1-u)*v[k,i,j-1]+u*v[k,i,j])*h
            a = advance(za,zb,a,h)
            b = advance(ya,yb,b,h)
            c = advance(xa,xb,c,h)
            left -= dt
            if dt==tz:
                k += 1 if a>.5 else -1
                a = 0. if a>.5 else 1.
                assert 0<=k<nz
            if dt==ty:
                i += 1 if b>.5 else -1
                b = 0. if b>.5 else 1.
                assert 0<=i<ny
            if dt==tx:
                j = (j+(1 if c>.5 else -1))%nx
                c = 0. if c>.5 else 1.
        idx[p,0],idx[p,1],idx[p,2] = k,i,j
        frac[p,0],frac[p,1],frac[p,2] = a,b,c


def targets(g,folder,z):
    with np.load(folder/'source.npz') as f:
        d = dict(f)
    values = []
    for seed in (257,258):
        ev,w,start,idx,frac = sample(d,g,seed)
        with np.load(folder/f'sample-{seed}.npz') as f:
            end = f['idx']
            np.testing.assert_array_equal(ev,f['ev'])
            np.testing.assert_array_equal(start,f['start'])
            a,b,c = end.T
            keep = masks(d)[:2].any(0)[ev]&(a>=0)&(z[a]>=1700)&(z[a]<2500)&(tile(g)[b,c]==23)
            values.append([v[keep] for v in (w,start,idx,frac,end,d['burial'][ev])])
    return [np.concatenate(v) for v in zip(*values,strict=True)]


def run(code,n,by_age=False):
    exp = Pair(code,n,1,L)
    g,e,d = exp.g,exp.e,exp.d
    folder = dest(code,n)
    z = (R-g.r[:-8])/1000
    levels = np.searchsorted([1000.,1700.,2500.],z)
    w,start,idx,frac,end,age = targets(g,folder,z)
    scale = 180/n
    lon0 = (idx[:,2]+frac[:,2]-.5)*scale
    with np.load(folder/'flow.npz') as f:
        fields,vol = f['p'],f['vol']
    parts = np.zeros((len(w),4,len(SPLIT if by_age else NAMES)))
    labels = Young(g,e)
    labels.masks = split(d)
    a = np.zeros(g.shape)
    c = np.zeros_like(a)
    pair = masks(d)[:2].any(0)
    ell = mf.alm_l(L)
    history = []
    for t in range(249,-1,-1):
        p = fields[t]
        q = faces(g,p)
        extra = exp.ex.flux(vol[t])
        for v,b in zip(q,extra):
            v += b
        if start.max()>t:
            upper = g.incoming(e,t+1,L)
            x = g.thermal(c,L)+upper
            sheet = (g.p.interface_load[ell].T*x).sum(0)
            np.testing.assert_array_equal(p,potential(g,np.vstack((x,sheet))))
            def east(b):
                return faces(g,b)[2]
            def force(b):
                return east(potential(g,np.vstack((b,np.zeros_like(sheet)))))
            if by_age:
                fields_by_age = [g.thermal(b,L) for b in labels.tags]
                fields_by_age.extend([x-upper-sum(fields_by_age),upper])
                terms = [force(b) for b in fields_by_age]
                for b in fields_by_age:
                    reaction = (g.p.interface_load[ell].T*b).sum(0)
                    terms.append(east(g.k[:,:,-1]*reaction))
                terms.append(extra[2])
            else:
                own = g.thermal(a,L)
                terms = [force(own),force(x-upper-own),force(upper),east(g.k[:,:,-1]*sheet),extra[2]]
                terms += [east(p*((ell>=lo)&(ell<hi))) for lo,hi in ((1,2),(2,3),(3,9),(9,25))]
            for v in ([terms] if by_age else (terms[:5],terms[4:])):
                np.testing.assert_allclose(sum(v),q[2],rtol=0,atol=1.e-10*abs(q[2]).max())
            integrate(t,q,np.stack(terms),g.volume,idx,frac,start,parts,levels)
        if t%10==0:
            history.append(parts.sum(1)*scale)
        _,heat = base.injection(g,e,t,1.)
        tag = np.zeros_like(heat)
        take = pair&(e.enter>=t)&(e.enter<t+1)
        np.add.at(tag,tuple(v[take] for v in e.bins),d['mass'][take])
        cfl,err = base.check(q,g.volume,g.layer,vol[t])
        assert err<1.e-10
        sub = max(1,int(np.ceil(cfl/.45)))
        h = 1./sub
        if by_age:
            labels.start(t)
        for _ in range(sub):
            if by_age:
                labels.step(c,q,h)
            else:
                transport(a,g.volume,q,h,carrier=c)
                a[g.layer] += tag*h/g.volume[g.layer]
            transport(c,g.volume,q,h)
            c[g.layer] += heat*h/g.volume[g.layer]
        if by_age:
            labels.diffuse(c,1.)
            labels.finish(c)
        else:
            g.conduct(a,1.)
            g.conduct(c,1.)
        if t%50==0:
            print(code,n,t,flush=True)
    np.testing.assert_array_equal(idx,end)
    parts *= scale
    delta = (idx[:,2]+frac[:,2]-.5)*scale-lon0
    if by_age:
        with np.load(folder/'drift.npz') as f:
            ref = f['parts']
            np.testing.assert_allclose(parts[:,:,:3].sum(2),ref[:,:,0],rtol=0,atol=1.e-6)
            np.testing.assert_allclose(parts[:,:,5:10].sum(2),ref[:,:,3],rtol=0,atol=1.e-6)
    tests = [parts] if by_age else (parts[:,:,:5],parts[:,:,4:])
    errors = [abs((v.sum((1,2))-delta+180)%360-180).max() for v in tests]
    print('errors',errors)
    assert max(errors)<1.e-6
    np.savez(folder/('ages.npz' if by_age else 'drift.npz'),w=w*.5,age=age,lon0=lon0,delta=delta,parts=parts,
             history=history[::-1],errors=errors)


if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]),'ages' in sys.argv[3:])
