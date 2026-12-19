"""Matched paths and exact face-by-face longitude budget of the buried group."""
import sys
import numpy as np
from run258 import dest,prior,base,masks,faces,L,R
from path257 import sample
from paths256 import follow,locate
from drift257 import integrate

NAMES = ('pair','other','upper','boundary','displacement','lid','spin')


def run(code,n,key):
    folder = dest(code,n,key)
    g = base.Thermal(n,1,L)
    ex = base.Exchange(g)
    with np.load(prior(code,n)/'source.npz') as f:
        d = dict(f)
    parts = []
    for seed in (257,258):
        ev,w,start,idx,frac = sample(d,g,seed)
        take = masks(d)[0][ev]
        parts.append([v[take] for v in (ev,w,start,idx,frac)])
    ev,w,start,initial,origin = [np.concatenate(v) for v in zip(*parts,strict=True)]
    assert start.max()<125
    with np.load(folder/'flow.npz') as f:
        p,vol = f['p'],f['vol']
        swirl = f['spin'] if 'spin' in f else None
    def flow(t,split):
        q = faces(g,p[t,0])
        extra = ex.flux(vol[t])
        for a,b in zip(q,extra):
            a += b
        if swirl is not None:
            from lid258 import curl
            south,east = curl(swirl[t],n)
            q[1][:] += south
            q[2][:] += east
        else:
            east = np.zeros_like(q[2])
        if not split:
            return q
        total,pair,upper,sheet = p[t,:4]
        lid = p[t,4] if len(p[t])>4 else np.zeros_like(total)
        direct = total-pair-upper-sheet-lid
        bands = [faces(g,v)[2] for v in (pair,direct,upper,sheet)]
        bands.extend((extra[2],faces(g,lid)[2],east))
        np.testing.assert_allclose(sum(bands),q[2],atol=max(1.,abs(q[2]).max())*1.e-10,rtol=0)
        return q,np.stack(bands)
    idx,frac = initial.copy(),origin.copy()
    hit = np.full((len(ev),3),-1.)
    for t in range(124,-1,-1):
        follow(t,flow(t,False),np.empty((0,1,1,1)),g.volume,g.faces,idx,frac,start,hit,
               np.empty((len(ev),0)),1.)
    live = idx[:,0]>=0
    depth,pos = locate(g,idx,frac,False)
    depth[~live] = 300.
    ids,u = initial[live],origin[live]
    legs = np.zeros((len(ev),4,len(NAMES)))
    terms = legs[live]
    levels = np.searchsorted([1000.,1700.,2500.],(R-g.r[:-8])/1.e3)
    for t in range(124,-1,-1):
        q,drivers = flow(t,True)
        integrate(t,q,drivers,g.volume,ids,u,start[live],terms,levels)
    np.testing.assert_array_equal(ids,idx[live])
    np.testing.assert_allclose(u,frac[live],atol=1.e-10,rtol=0.)
    legs[live] = terms*180/n
    delta = (idx[:,2]+frac[:,2]-initial[:,2]-origin[:,2])*180/n
    err = abs((legs.sum((1,2))-delta+180)%360-180)[live].max()
    assert err<1.e-6
    if key=='P':
        for seed,src in zip((257,258),parts,strict=True):
            with np.load(prior(code,n)/f'sample-{seed}.npz') as f:
                j = masks(d)[0][f['ev']]
                ix = slice(0,len(src[0])) if seed==257 else slice(len(src[0]),None)
                np.testing.assert_array_equal(idx[ix],f['idx'][j])
    np.savez(folder/'paths.npz',ev=ev,w=.5*w,start=start,initial=initial,idx=idx,
             depth=depth,pos=pos,hit=hit,legs=legs,err=err,live=live)
    print(code,n,key,live.mean(),err)


if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]),sys.argv[3])
