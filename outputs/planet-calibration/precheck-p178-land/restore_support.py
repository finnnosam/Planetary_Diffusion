"""Return an earlier support field to every tracked interior endpoint on frozen columns."""
import json
import numpy as np
from planet_grid.fields import nearest_nodes, rotation
from planet_reviews.geography import marine_surface
from planet_reviews.atlas_terrain import readings
from scripts.earth_history import read_earth, equirect_nodes, reduce_grid
from recover import ROOT, OUT, restored
from columns import load


def fields(s, t):
    with np.load(OUT/f'surface{t:03}.npz') as f:
        air, total = f['air'], f['dyn']
    m = s.mantle
    assert m.wet_loaded and t <= -m.t0-m.p['dt_knot_myr']
    swells = m.swells(-t)
    background = m._knots_at(m.unplaced, -t)
    slab = air-background
    ratio = s.p['rho_mantle']/(s.p['rho_mantle']-s.p['rho_water'])
    amp = np.where(abs(total-air-swells) > abs(total-ratio*air-swells), ratio, 1.)
    result = dict(background=background, slab=slab, swell=swells, amplification=(amp-1)*air)
    np.testing.assert_allclose(sum(result.values()), total, atol=1e-7, rtol=0)
    return dict(**result, total=total), amp


def main():
    s, _ = restored(ROOT, None, True)
    g = s.g
    with np.load(OUT/'paths.npz') as d:
        end = d['track'][-1]
    with np.load(OUT/'cohorts.npz') as d:
        common, strict = d['common'], d['strict']
        reads = {'raw': d['z'], 'marine': d['marine']}
    for age in range(249, -1, -1):
        s.mantle.advance(-age, 1.)
        if age == 80:
            old, _ = fields(s, age)
    now, amp = fields(s, 0)
    z, level = load(s, 0)
    nodes, inv = np.unique(end[common], return_inverse=True)
    weight = g.area[common]
    den = np.bincount(inv, weights=weight)
    def mapped(val):
        return np.bincount(inv, weights=weight*val[common])/den
    print('endpoints', common.sum(), len(nodes), 'coverage Mkm2', g.area[nodes].sum()/1e12)
    print('mean change in dynamic relief, m', *old)
    change = {}
    for kind, h in reads.items():
        for name, m in [('all', common), ('strict', strict)]:
            mask = m & (h[0] > 0) & (h[-1] <= 0)
            delta = {k: np.average(now[k][end[mask]]-old[k][mask], weights=g.area[mask]) for k in old}
            change[name+kind] = delta
            print(name, kind, *np.round(list(delta.values()), 1))
    repl = dict(actual=now['total'][nodes])
    for k in old:
        repl[k] = now['total'][nodes]+mapped(old[k])-now[k][nodes]
    for degrees in (90, 180, 270):
        rot = rotation(np.array([0., 0., 1.]), np.radians(degrees))
        j = nearest_nodes(g, g.xyz[nodes]@rot.T)
        repl[str(degrees)] = now['total'][nodes]+amp[nodes]*(now['background'][j]-now['background'][nodes])
    idx = equirect_nodes(g, 720)
    target = readings(read_earth(0))
    origin = s.dyn.copy()
    result = {}
    for name, values in repl.items():
        s.dyn[nodes] = values
        v, _, sea = s.surface()
        if name == 'actual':
            np.testing.assert_allclose(v, z, atol=1e-8, rtol=0)
        assert abs(np.maximum(-v, 0)@g.area/1e9-s.p['water_volume_km3']) < 1.
        score = readings(reduce_grid(v[idx], 4))
        row = dict(sea=sea, terrain=score)
        for kind, a in reads.items():
            b = (marine_surface(v, g)[0] if kind == 'marine' else v)[end]
            for group, mask in [('all', common), ('strict', strict)]:
                fresh = mask & (a[0] > 0) & (a[-1] <= 0)
                gain = mask & (b > 0) & (a[-1] <= 0)
                loss = mask & (b <= 0) & (a[-1] > 0)
                row[group+kind] = dict(recovered=100*g.area[gain & fresh].sum()/g.area[fresh].sum(),
                                       gained=g.area[gain].sum()/1e12, lost=g.area[loss].sum()/1e12,
                                       net=(g.area[gain].sum()-g.area[loss].sum())/1e12)
            r = row['all'+kind]
            print(name, kind, 'recovered %, gain, loss, net, strict net, global land %, error pp',
                  *np.round([*r.values(), row['strict'+kind]['net'], score[kind]['land_pct'],
                             abs(score[kind]['land_pct']-target[kind]['land_pct'])], 2))
        result[name] = row
        if name == 'total':
            np.savez_compressed(OUT/'earlier.npz', z=v, nodes=nodes)
    s.dyn = origin
    (OUT/'support.json').write_text(json.dumps(dict(delta=change, results=result), allow_nan=False, indent=2))


if __name__ == '__main__':
    main()
