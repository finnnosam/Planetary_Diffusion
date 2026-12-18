"""Fixed confirmed deposits. Recompute mantle flow as deep parcels move."""
from types import SimpleNamespace
import sys
import numpy as np
from earth244 import OUT, PATHS, R, mf, CubeSphere, fields, kernels, metrics, rms, prod, compare_depth, save
from parcels244 import data, RADII, FACTORS, DEPTHS
from budget244 import gradients
from compare234 import P

from drift233 import Drift


def run(n):
    d = data('continuity')
    r = mf.SlabRecord(P['slab_dip_deg'])
    k = kernels(tuple(RADII))[1]
    g = CubeSphere(217)
    f = SimpleNamespace(kernels=k,lmax=31,g=g)
    if n:
        drift = Drift(f,fine=True)
    def loads(l):
        return r.layer_loads(300e3,len(RADII),R,l,factor=FACTORS)
    err = 0.
    for t in range(249,-1,-1):
        for i in range(n or 1):
            if n:
                drift.potential = np.einsum('ijk,kj->ij',drift.v,loads(8))
            dt = 1/(n or 1)
            now = -t-1+(i+1)*dt
            r.advance(dt,R,arrival=now)
            if n and np.any(r.z>mf.Z_660_M):
                drift.move(r,dt,now)
        r.merge(g,300e3)
        j = d['confirmation']==t
        r.deposit(d['pos'][j],d['direction'][j],d['mass'][j],d['speed'][j],-d['burial'][j])
        err = max(err,abs(r.deposited_kg-r.total_mass()-r.exited_kg)/max(1.,r.deposited_kg))
        if t%25==0:
            print(n,t,r.size,err,flush=True)
    np.testing.assert_allclose(d['mass'].sum(),r.deposited_kg,rtol=1.e-11)
    assert err<1.e-11
    x = loads(31)
    if not n:
        with np.load(PATHS['continuity']/'loads.npz') as a:
            np.testing.assert_allclose(x,a['loads'],atol=1.e-7,rtol=1.e-10)
    else:
        save(OUT/f'motion-{n}.csv',drift.rows)
    np.savez(OUT/f'drift-{n}.npz',loads=x,error=err)


def compare():
    k = kernels(tuple(RADII))[1]
    rows,parts = [],[]
    for i in (0,1,2):
        with np.load(OUT/f'drift-{i}.npz') as f:
            x,err = f['loads'],float(f['error'])
        n,h,s,_ = fields(k,x)
        h = h.sum(0)
        if i==0:
            x0,a,b = x,n,h
            last_n,last_h = n,h
        rows.append(dict(updates=i,error=err,**metrics(n,h),**compare_depth(s)[0],
                         geoid_step=rms(n-last_n),relief_step=rms(h-last_h,1,31)))
        last_n,last_h = n,h
        z = (R-RADII)/1e3
        for tag,g in gradients(a,n).items():
            total = 0.
            for band,lo,hi in DEPTHS[1:]:
                v = k.geoid((x-x0)*((z>=lo)&(z<hi))[:,None])
                parts.append(dict(updates=i,obs=tag,band=band,change=prod(v,g)))
                total += prod(v,g)
            np.testing.assert_allclose(total,prod(n-a,g),atol=1.e-10)
    save(OUT/'drift.csv',rows)
    save(OUT/'drift-depth.csv',parts)


if __name__=='__main__':
    if len(sys.argv)>1:
        run(int(sys.argv[1]))
    else:
        compare()
