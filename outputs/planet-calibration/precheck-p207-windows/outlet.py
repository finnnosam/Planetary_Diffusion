"""Pin down cells responsible for the 22 Ma change in access."""
import copy
import numpy as np

from scripts.earth_windows import ROOT,CACHE,OUT,forced,reference,digest,water
from scripts.earth_window_read import Regions, instrument
from scripts.earth_event_atlas import save, coords
from erosion import measure


def copy_start(s,h):
    """Share only geometry, the two flexure solvers and time knots read unmodified."""
    static = [s.g,s.flex_dry,s.flex_wet,s.mantle.unplaced,s.mantle.measured,s.mantle.knots]
    return copy.deepcopy((s,h),{id(v):v for v in static})


def site():
    sim,h = forced.resume(ROOT,23,CACHE)
    g = sim.g
    reg = Regions(g)
    node = reg.anchors['Amazon_west']
    q = reg.masks['Amazon']&(reg.paths['key'][23]>=0)
    k = 169126
    radius = g.radius*np.arccos(np.clip(g.xyz@g.xyz[k],-1.,1.))/1e3
    prev = sim._surface[1]
    flags = (sim.z_last<0)!=(prev<0)
    pts = np.flatnonzero((radius<=300)|np.isin(np.arange(g.size),[168913,168910]))
    rows,sites = [],[]
    sig = reference()
    x,y = coords(g.xyz)
    baseline = None
    def pair(label,sel):
        nonlocal baseline
        sel = np.broadcast_to(sel,flags.shape)
        s,hosts = copy_start(sim,h)
        assert digest(s.state())==sig['23']
        s.z_last = np.where(sel,prev,sim.z_last)
        instrument(s)
        forced.drive(s,hosts,ROOT/'stages',23)
        z = s._surface[1]
        if label=='control':
            assert digest(s.state())==sig['22']
            baseline = copy.copy(s)
            baseline.sea_level = s.loading_sea_level
        water(s)
        frozen = copy.copy(baseline)
        frozen.dyn = s.dyn
        zf,_,sea = frozen.surface()
        if label=='control':
            np.testing.assert_array_equal(zf,z)
        for mode,alt,level in [('evolved',z,s.sea_level),('frozen',zf,sea)]:
            m = measure(g,reg.paths,q,node,22,mode,alt,level)
            rows.append(dict(arm=label,toggled=(flags&sel).sum(),**m))
        print(label,int((flags&sel).sum()),'evolved frozen',
              *[round(float(r['sill']),2) for r in rows[-2:]],flush=True)
        d = s.diagnostic
        for j in pts:
            sites.append(dict(arm=label,node=j,lon=x[j],lat=y[j],distance=radius[j],
                              before=sim.z_last[j],committed=prev[j],flag=flags[j],changed=flags[j]&sel[j],
                              dyn=s.dyn[j],diff=s.dyn[j]-baseline.dyn[j],pre=d['pre'][j],
                              deposit=d['deposit'][j],cut=d['cut'][j],frozen=zf[j],z=z[j]))
        save(OUT/'outlet.csv',rows)
        save(OUT/'outlet-sites.csv',sites)
        return rows[-2]['sill']
    print('Within 75 km',np.flatnonzero(flags&(radius<=75)),flush=True)
    pair('control',False)
    pair('all',True)
    for r in (300,150,75):
        near = radius<=r
        pair(f'within{r}',near)
        pair(f'except{r}',~near)
    for j in np.flatnonzero(flags&(radius<=75)):
        only = np.arange(g.size)==j
        pair(f'only{j}',only)
        pair(f'omit{j}',~only)


if __name__=='__main__':
    site()
