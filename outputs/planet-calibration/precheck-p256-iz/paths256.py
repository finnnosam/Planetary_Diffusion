"""Non-diffusing markers in the finite volume velocity field.

On each coordinate use swept volume fraction within the current cell. The
normal flux varies linearly between its two faces. Each coordinate then has
an exact solution until the first face crossing. Fluxes agree on either side.
"""
import sys
import numpy as np
from numba import njit
from run256 import OUT, R, turn, faces, base, footprint
NODES,WEIGHTS = np.polynomial.legendre.leggauss(4)

@njit(inline='always')
def transit(a,b,s,inv):
    # ds/dt = (a + (b-a)*s) / volume
    v = a+(b-a)*s
    if v>0 and b>0:
        dist = 1-s
    elif v<0 and a<0:
        dist = -s
    else:
        return 1.e50
    u = (b-a)*dist/v
    if u<=-1.:
        return 1.e50
    return (np.log1p(u)/u if u!=0. else 1.)*dist/(v*inv)


@njit(inline='always')
def advance(a,b,s,h):
    x = (b-a)*h
    return min(1.,max(0.,s+(a+(b-a)*s)*h*(np.expm1(x)/x if x else 1.)))


@njit(cache=True)
def follow(t,q,terms,vol,radii,idx,frac,start,hit,ledger,step):
    z,y,x = q
    nz,ny,nx = x.shape
    for p in range(len(start)):
        k,i,j = idx[p]
        if start[p]<=t or k<0:
            continue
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
            dt = min(left,tz,ty,tx,step)
            if abs(zb-za)*inv*dt>.5:
                dt = .5/(abs(zb-za)*inv)
            assert dt>=0
            r3 = radii[k]**3
            width = r3-radii[k+1]**3
            top = (r3-a*width)**(1./3)
            # Integrate each radial contribution over this actual segment.
            # Four-point Gauss in time, including the radial Jacobian.
            for h in range(4):
                u = .5*(1+NODES[h])
                s = advance(za,zb,a,u*dt*inv)
                jac = width/(3*(r3-s*width)**(2./3))*dt*inv*WEIGHTS[h]/2000
                for l in range(len(terms)):
                    w = terms[l]
                    ledger[p,l] += ((1.-s)*w[k,i,j]+s*w[k+1,i,j])*jac
            a = advance(za,zb,a,dt*inv)
            b = advance(ya,yb,b,dt*inv)
            c = advance(xa,xb,c,dt*inv)
            bottom = (r3-a*width)**(1./3)
            for l in range(3):
                r = R-(1700+l*400)*1000.
                if hit[p,l]<0 and top>=r and bottom<r:
                    s = (r3-r**3)/width
                    v = za+(zb-za)*s
                    d = (zb-za)*(a-s)/v
                    after = (a-s)/(v*inv)*(np.log1p(d)/d if d else 1.)
                    hit[p,l] = t+left-dt+after
            left -= dt
            if dt==tz:
                k += 1 if a>.5 else -1
                a = 0. if a>.5 else 1.
                if k<0:
                    break
                assert k<nz
            if dt==ty:
                i += 1 if b>.5 else -1
                b = 0. if b>.5 else 1.
                assert 0<=i<ny
            if dt==tx:
                j = (j+(1 if c>.5 else -1))%nx
                c = 0. if c>.5 else 1.
        idx[p,0],idx[p,1],idx[p,2] = k,i,j
        frac[p,0],frac[p,1],frac[p,2] = a,b,c


def locate(g,idx,frac,rotate):
    k,i,j = idx.T
    a,b,c = frac.T
    r = np.cbrt((1-a)*g.faces[k]**3+a*g.faces[k+1]**3)
    phi = (j+c-.5)*g.delta
    z = (1-b)*np.cos(i*g.delta)+b*np.cos((i+1)*g.delta)
    s = np.sqrt((1-z)*(1+z))
    pos = np.column_stack((s*np.cos(phi),s*np.sin(phi),z))
    if rotate:
        pos = pos[:,[2,1,0]]*[-1.,1.,1.]
    return (R-r)/1000,pos


def markers(g,src,mode):
    rot = mode in ('rotate','both')
    rng = np.random.default_rng(256)
    p = src['cross']
    m = len(p)
    variants = [p]
    # Four independent samples in the cells that receive the injection.
    if mode in ('foot','both'):
        for u in range(4):
            pts = np.empty_like(p)
            choice = rng.integers(32,size=m)
            for k,q in enumerate(footprint(p)):
                pts[choice==k] = q[choice==k]
            variants.append(pts)
    else:
        variants += [p]*4
    x = np.vstack(variants)
    if rot:
        x = turn(x)
    i,j = g.bin(x)
    idx = np.column_stack((np.full_like(i,g.layer),i,j))
    frac = rng.random(idx.shape)
    a = g.faces[g.layer]**3
    frac[:m,0] = (a-(R-660000.)**3)/(a-g.faces[g.layer+1]**3)
    top,bot = np.cos(i[:m]*g.delta),np.cos((i[:m]+1)*g.delta)
    frac[:m,1] = (top-x[:m,2])/(top-bot)
    frac[:m,2] = (np.arctan2(x[:m,1],x[:m,0])/g.delta+.5)%1
    assert frac.min()>=0 and frac.max()<=1
    start = np.tile(np.floor(src['enter']),5)+rng.random(len(idx))
    start[:m] = src['enter']
    depth,pos = locate(g,idx,frac,rot)
    np.testing.assert_allclose(pos[:m],p,atol=1.e-11)
    np.testing.assert_allclose(depth[:m],660.,atol=1.e-9)
    return idx,frac,start,depth


def run(code,mode,step):
    dest = OUT/f'{code}-{mode}'
    rotate = mode in ('rotate','both')
    with np.load(dest/'entry.npz') as f:
        src = dict(f)
    n = 64 if mode=='fine' else 48
    g = base.Thermal(n,2 if mode=='radial' else 1,24)
    ex = base.Exchange(g)
    idx,frac,start,initial = markers(g,src,mode)
    hit = np.full((len(idx),3),-1.)
    ledger = np.zeros((len(idx),5))
    with np.load(dest/'flux.npz') as f:
        parts,vol = f['parts'],f['vol']
    for t in range(99,-1,-1):
        if start.max()<=t:
            continue
        p,own,upper,sheet = parts[t]
        q = faces(g,p)
        extra = ex.flux(vol[t])
        for v,w in zip(q,extra):
            v += w
        terms = [faces(g,a)[0] for a in (own,p-own-upper-sheet,upper,sheet)]
        terms.append(extra[0])
        np.testing.assert_allclose(sum(terms),q[0],rtol=1.e-10,atol=1.e-10*abs(q[0]).max())
        follow(t,q,np.stack(terms),g.volume,g.faces,idx,frac,start,hit,ledger,step)
    depth,pos = locate(g,idx,frac,rotate)
    depth[idx[:,0]<0] = 300.
    error = abs(depth-initial-ledger.sum(1))
    assert np.all(hit[:,0]>=hit[:,1]) and np.all(hit[:,1]>=hit[:,2])
    for j in range(3):
        assert (hit[depth>1700+400*j,j]>=0).all()
    print(dest.name,len(idx),step,'max km error',error.max(),flush=True)
    assert error.max()<.001
    np.savez(dest/('markers.npz' if step==1 else 'small.npz'),depth=depth,pos=pos,hit=hit,start=start,
             initial=initial,ledger=ledger,error=error)


if __name__=='__main__':
    run(sys.argv[1],sys.argv[2],float(sys.argv[3]) if len(sys.argv)>3 else 1.)
