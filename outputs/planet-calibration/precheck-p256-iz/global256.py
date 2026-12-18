"""Exact residual power attribution for the global deep layer on a common grid."""
import numpy as np
import ducc0
from gravity256 import CODES, MODELS, OUT, R, RADII, OBS, observed, save, prod, L, kernels


def region(n):
    mu,w = np.polynomial.legendre.leggauss(n)
    lat = np.degrees(np.arcsin(mu[::-1]))
    lon = np.arange(2*n)*180/n
    cell = ((lat[:,None]+90)//30*6+np.floor(lon/60)).astype(int)
    return cell,w[::-1,None]*(np.pi/n)


def synth(v,n):
    return ducc0.sht.synthesis_2d(alm=v[None],spin=0,geometry='GL',lmax=31,ntheta=n,nphi=2*n,nthreads=1)[0]


def split(r,x,n,cell,area):
    k = kernels('sh08',tuple(r))[1]
    z = (R-r)/1000
    gain = k.geoid_kernels()[0]
    fields = np.zeros((2,36,len(L)),complex)
    # Project masked loads onto the real harmonic basis. Only degrees
    # 2-8 enter the geoid residual, so use compact transforms here.
    idx = np.flatnonzero(L<=8)
    for i in np.flatnonzero((z>=1700)&(z<2500)):
        v = x[i].copy()
        v[0] = 0.
        density = synth(v,n)*area
        for j,w in enumerate((density.clip(min=0),density.clip(max=0))):
            for h in range(36):
                b = ducc0.sht.adjoint_synthesis_2d(map=np.where(cell==h,w,0.)[None],spin=0,
                                                    geometry='GL',lmax=8,nthreads=1)[0]
                fields[j,h,idx] += b*gain[L[idx],i]
    expected = k.geoid(x*((z>=1700)&(z<2500))[:,None])
    use = (L>=2)&(L<=8)
    np.testing.assert_allclose(fields.sum((0,1))[use],expected[use],atol=1.e-8,rtol=0)
    return fields


def measure(n):
    grid = region(n)
    refs = {}
    for name in MODELS:
        z,a,b = observed(name)
        refs[name] = split(R-z*1000,a+b,n,*grid)
    for code in CODES:
        with np.load(OUT/f'{code}-control'/'final.npz') as f:
            current = f['y'][0]
            sim = split(np.r_[R-f['z']*1000,RADII[:8]],f['full'],n,*grid)
        for name,ref in refs.items():
            change = ref-sim
            total = change.sum((0,1))
            for corr,obs in OBS.items():
                norm = prod(obs,obs)
                def vr(x):
                    return 1-prod(x-obs,x-obs)/norm
                start = vr(current)
                end = vr(current+total)
                check = 0.
                for sign,delta in [('positive',change[0]),('negative',change[1]),('both',change.sum(0))]:
                    for j in range(-1,36):
                        dx = delta[j] if j>=0 else delta.sum(0)
                        share = prod(dx,2*(obs-current)-total)/norm
                        if j>=0 and sign!='both':
                            check += share
                        yield dict(n=n,code=code,model=name,correction=corr,sign=sign,cell=j,
                                   west=j%6*60 if j>=0 else -1,south=j//6*30-90 if j>=0 else -91,
                                   start=start,end=end,alone=vr(current+dx),share=share,
                                   degree2=prod(dx,2*(obs-current)-total,2,2)/norm,
                                   degree3=prod(dx,2*(obs-current)-total,3,3)/norm)
                np.testing.assert_allclose(check,end-start,atol=1.e-8,rtol=0)


if __name__=='__main__':
    rows = [r for n in (90,180) for r in measure(n)]
    save(OUT/'global.csv',rows)
