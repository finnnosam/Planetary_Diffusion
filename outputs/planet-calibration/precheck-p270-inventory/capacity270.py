"""Integrate exact overlaps of the transported volume fractions with the audit shells."""
from inventory270 import (np, OUT, save, read, CODES, R, mf, RHO, shell, file, load, weights)
from paths270 import LAYERS
from score270 import CASES
from trench270 import peak


def columns(path,lo,hi):
    with np.load(path) as data:
        r,rock,cold,hot = (data[k] for k in ('faces','rock','cold','hot'))
    n = rock.shape[1]
    top = np.minimum(r[:-1],R-lo*1000)
    bottom = np.maximum(r[1:],R-hi*1000)
    include = top>bottom
    dv = np.maximum(top**3-bottom**3,0.)/3.
    theta = np.linspace(0,np.pi,n+1)
    area = -np.diff(np.cos(theta))[:,None]*np.pi/n
    v = dv[:,None,None]*area
    np.testing.assert_allclose(v.sum()*2*n,shell(lo,hi),rtol=1.e-12)
    z = R-(top+bottom)*.5
    rho = mf.prem_lower_mantle_density(z/1000)
    factor = RHO/rho
    # Evaluate unsmoothed columns. This also gives an upper bound on
    # all positive angular averages of the piecewise-constant cells.
    def column(field):
        return (field*dv[:,None,None]).sum(0)/dv.sum()
    occ = column(rock)
    compressed = column(rock*factor[:,None,None])
    coldK = column(weights(z[:,None,None],cold))
    warmK = column(weights(z[:,None,None],hot))
    return dict(mean=(occ*area).sum()/(4*np.pi),peak=occ.max(),
                peakCell=rock[include].max(),compressed=compressed.max(),
                coldK=coldK.max(),hotK=warmK.max(),netColdK=(coldK-warmK).max())


def history(code,rows):
    """Follow today's peak contributors backwards, retaining the modern weights."""
    point = peak(code,read(OUT/'resolved.csv'))
    path = file(code,'coupled')
    d,a,v = load(code,path)
    tr = np.load(path.parent/(code+'-all.npy'),mmap_mode='r')
    i = v['z']>=2800.e3
    ids = v['ids'][i]
    rock = weights(v['z'][i],d['mass'][ids],a[ids])[0]
    poly = np.arange(16)*2.+1
    weight = rock*np.polynomial.legendre.legval(v['pos'][i]@point,poly)**2/256/shell(2800,2891)
    keep = (d['donor'][ids]==926)&(d['burial'][ids]>=50)&(d['burial'][ids]<100)
    for step,snap in enumerate(tr[:11]):
        take = keep&np.isfinite(snap[ids,3])
        if not take.any():
            continue
        j = ids[take]
        z,live = snap[j,3:].astype(float).T
        w = weight[take]
        p = np.average(snap[j,:3],axis=0,weights=w)
        p /= np.linalg.norm(p)
        rows.append(dict(code=code,ma=step*10,part=w.sum(),depth=w@z/w.sum()/1000,
                   deep=w[z>=1700.e3].sum(),bottom=w[z>=2800.e3].sum(),
                   live=w@live/w.sum(),lon=np.rad2deg(np.arctan2(p[1],p[0])),lat=np.rad2deg(np.arcsin(p[2]))))


if __name__=='__main__':
    rows,trace = [],[]
    for code in CODES:
        history(code,trace)
        for case in CASES:
            for lo,hi in LAYERS:
                rows.append(dict(code=code,case=case,lo=lo,**columns(OUT/f'{code}-{case}.npz',lo,hi)))
    save(OUT/'capacity.csv',rows)
    save(OUT/'trace.csv',trace)
