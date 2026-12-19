"""Positive-volume tests on the saved coupled histories. All distances in metres."""
import sys
from pathlib import Path
from ducc0.healpix import Healpix_Base
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p269-density'))
from base269 import CODES, file, supply, save, read, R, mf, np, OUT as LAST
from area267 import areas, LIMIT
from wall262 import UNIT, WALL
from thermal247 import CP, PER_J

OUT = LAST.parent/'earth-inventory-270'
OUT.mkdir(exist_ok=True)
BANDS = [(1700, 2500), (2500, 2891)]
THICK = 95.e3
RHO = 3300.


def shell(lo, hi):
    return 4*np.pi/3*((R-1000*lo)**3-(R-1000*hi)**3)


def weights(z, m, area=None):
    """Reference kg per degree of local contrast per cubic metre."""
    rho = mf.prem_lower_mantle_density(z/1000)
    alpha = mf.ALPHA_GDH1*mf.alpha_ratio(z/1000)
    per_k = rho*alpha/mf.thermo_ratio(z/1000)
    thermal = m/per_k
    if area is None:
        return thermal
    rock = THICK*RHO*area/rho
    return rock, thermal, m/(CP*PER_J*rho)


def check(path, d, a, v):
    log = read(path.with_suffix('.csv'))
    assert len(log)==500 and max(float(r['error']) for r in log)<1.e-10
    np.testing.assert_allclose([float(r['tw']) for r in log], 15., atol=1.e-8, rtol=0.)
    end = log[-1]
    ids, live = v['ids'], v['live']
    assert len(np.unique(ids))==len(ids) and ids.min()>=0 and ids.max()<len(a)
    assert ((live>=0)&(live<=1)).all() and (v['hm']>=0).all()
    assert max(v['hz'].max(),v['z'].max())<=LIMIT
    source = d['mass'].sum()
    m = d['mass'][ids]
    np.testing.assert_allclose([m.sum()+float(end['rock_exit']),
        m@live-v['hm'].sum()+float(end['export'])+7500*UNIT], source, rtol=1.e-10)
    exited = np.ones(len(a), bool)
    exited[ids] = False
    np.testing.assert_allclose(a[ids].sum()+a[exited].sum(), a.sum(), rtol=1.e-12)
    temp = np.array([float(r['wall_K']) for r in log])
    return dict(count=len(ids), exited=exited.sum(), entering=a.sum()*THICK,
                leaving=a[exited].sum()*THICK, remaining=a[ids].sum()*THICK,
                minK=temp.min(), maxK=temp.max(), cold=(m@live)/UNIT, warm=v['hm'].sum()/UNIT,
                error=max(float(r['error']) for r in log))


def load(code, path):
    d = supply(code,500)
    a = areas(code,d)
    with np.load(path) as f:
        v = {k:f[k] for k in ('ids','pos','z','live','hp','hz','hm','maximum')}
    return d, a, v


def measure(d, a, v, lo, hi, n, rotation, **meta):
    grid = Healpix_Base(n,'RING')
    vol = shell(lo,hi)/grid.npix()
    def cells(p):
        ix = grid.vec2pix(p@rotation)
        return lambda q: np.bincount(ix,q,minlength=grid.npix())/vol
    def inside(z):
        return (z>=lo*1000)&(z<hi*1000)
    i,j = inside(v['z']), inside(v['hz'])
    ids = v['ids'][i]
    m = d['mass'][ids]*v['live'][i]
    cold,hot = cells(v['pos'][i]),cells(v['hp'][j])
    rock,t,q = weights(v['z'][i],m,a[ids])
    warm = hot(weights(v['hz'][j],v['hm'][j]))/1500
    occ = cold(rock)
    full = cold(THICK*a[ids])
    heat = cold(t)/1500
    fixed = cold(q)/1500
    total = occ+warm
    def excess(x):
        return np.maximum(x-1,0).sum()/x.sum()
    return dict(**meta,lo=lo,hi=hi,n=n,rock=occ.mean(),hot=warm.mean(),
                background=1-total.mean(),meanK=t.sum()/rock.sum(),coreK=q.sum()/rock.sum(),
                maxK=(t/rock).max(),coldPeak=occ.max(),warmPeak=warm.max(),
                thermalPeak=(heat+warm).max(),fixedPeak=fixed.max(),peak=total.max(),
                thin=(occ*.5+warm).max(),uncompressed=(full+warm).max(),
                halfContrast=(occ+2*warm).max(),over=(occ>1).mean(),excess=excess(occ),
                joint=excess(total),thermalExcess=excess(heat+warm))


def main():
    rows, checks = [], []
    for code in CODES:
        path = file(code,'coupled')
        d,a,v = load(code,path)
        ledger = check(path,d,a,v)
        checks.append(dict(code=code,**ledger))
        print(code,ledger,flush=True)
        with np.load(path) as data:
            if code==CODES[0]:
                prefix = data['x'][50:]
            else:
                np.testing.assert_array_equal(prefix,data['x'][50:])
        rng = np.random.default_rng(270)
        rotations = [np.eye(3)]+[np.linalg.qr(rng.normal(size=(3,3)))[0] for _ in range(3)]
        for lo,hi in BANDS+[(a,b) for a,b in zip([1700,1900,2100,2300,2500,2700,2800],
                                                 [1900,2100,2300,2500,2700,2800,2891])]:
            for n in (2,4,8,16):
                for k,rot in enumerate(rotations):
                    row = measure(d,a,v,lo,hi,n,rot,code=code,turn=k)
                    rows.append(row)
                    if k==0 and ((lo,hi) in BANDS or n==8):
                        print(lo,hi,n,*(round(row[key],4) for key in
                          ('rock','hot','meanK','maxK','coldPeak','warmPeak','thermalPeak','peak','excess')),flush=True)
    save(OUT/'cells.csv',rows)
    save(OUT/'ledgers.csv',checks)


if __name__=='__main__':
    main()
