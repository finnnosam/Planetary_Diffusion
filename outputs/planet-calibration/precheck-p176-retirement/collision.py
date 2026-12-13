"""Change only the final deposition of the preceding step's collision volume."""
import json
from concurrent.futures import ProcessPoolExecutor
from unittest.mock import patch
import numpy as np
from paired import DATA, ROOT, OUT, drive, resume, original_return
from scripts import earth_forced as driver


def instrument(s,case,sites):
    g = s.g
    a = g.area
    spread = s._spread_collision
    geom = s._tent_return_geometry
    before = {p.id:p.thick.copy() for p in s.plates}
    data = {}
    def capture(volume):
        out = spread(volume)
        data['volume'] = out
        return out
    def correct(k,pl,wn,own):
        result = geom(k,pl,wn,own)
        w,cs,f = s._tent[k]
        v = data['volume'][w]
        js = s._claim_idx[k,w]
        old = np.bincount(js,weights=v,minlength=g.size)
        alt = np.bincount(cs.ravel(),weights=(v[:,None]*f).ravel(),minlength=g.size)
        for mask in (pl.cont,~pl.cont):
            np.testing.assert_allclose(old[mask].sum(),alt[mask].sum(),rtol=1e-10)
        expected = before[pl.id]+(old/a).astype('f')
        np.testing.assert_array_equal(expected,pl.thick)
        if case!='original':
            pl.thick[:] = before[pl.id]
            if case=='overlap':
                pl.thick += (alt/a).astype('f')
        for j in np.flatnonzero((old>0)|(alt>0)):
            sites[pl.id,int(j)] = [float(before[pl.id][j]),int((js==j).sum()),float(old[j]/a[j]),float(alt[j]/a[j])]
        return result
    s._spread_collision = capture
    s._tent_return_geometry = correct
    return spread,geom


@original_return()
def test(task):
    age,case = task
    mode = 'material' if age==127 else 'separate'
    folder = (DATA/f'{mode}-130').resolve()
    rows = {int(-r['t']):r for r in map(json.loads,(folder/'history.jsonl').read_text().splitlines())}
    i = rows[age]['before_node']
    if age==127:
        s,hosts = resume(130)
        s.separate_grids,s.follow_material = True,True
    else:
        s,hosts = driver.resume(ROOT/'warm',125,folder)
    g = s.g
    region = g.xyz@g.xyz[i] > np.cos(450e3/g.radius)
    hosts,_ = drive(s,hosts,ROOT/'stages',age+3)
    assert s.z_last.max()==rows[age+2]['prior_m']
    original = s._update_rasters
    sites = {}
    def apply(*args,**kwargs):
        spread,geom = instrument(s,case,sites)
        original(*args,**kwargs)
        s._spread_collision,s._tent_return_geometry = spread,geom
    with patch.object(s,'_update_rasters',apply):
        hosts,_ = drive(s,hosts,ROOT/'stages',age+2)
    assert s.z_last.max()==rows[age+1]['prior_m']
    sources = []
    view = s._world_from
    def inspect(*a,**kw):
        view(*a,**kw)
        k = s.owner_slot[i]
        p = s.plates[k]
        ws,cs,f = s._tent[k]
        r = ws==i
        for j in np.unique(cs[r]):
            sources.append([p.id,int(j),float(f[r][cs[r]==j].sum()),float(p.thick[j]),sites.get((p.id,int(j)))])
    with patch.object(s,'_world_from',inspect):
        hosts,_ = drive(s,hosts,ROOT/'stages',age+1)
    if case=='original':
        assert s.z_last.max()==rows[age]['prior_m']
    result = dict(age=age,case=case,node=i,local=float(s.z_last[region].max()),peak=float(s.z_last.max()),
                  center=float(s.z_last[i]),sources=sources)
    print(result,flush=True)
    return result


if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool:
        rows = list(pool.map(test,[(a,c) for c in ['original','overlap','none'] for a in [127,122]]))
    (OUT/'collision.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
