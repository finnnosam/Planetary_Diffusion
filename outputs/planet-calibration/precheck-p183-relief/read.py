"""Volume-conserving surface reads on the observed columns, without evolving another step."""
import json
import sys
import numpy as np
from planet_reviews.geography import marine_surface
from scripts.earth_history import read_earth
from scripts.earth_start import comparison
from history import OUT, AGES, NAMES, controls, restored, equirect_nodes, reduce_grid

CASES = ('actual','thick','exposed','outside','moved','stable','sed','thermal','dyn','all',
         'large','geographic','movement')
MODES = ('raw','marine')


def solve(s,d,age,case):
    s.t = -age
    s.sea_level = float(d['loading'])
    s.world = w = {k.removeprefix('current_'):v for k,v in d.items() if k.startswith('current_')}
    mask = d['matched']
    hit = d['hit']>=.5
    moved = d['moved']>=.5
    groups = dict(thick=mask,exposed=mask&hit,outside=mask&~hit,moved=mask&moved,
                  stable=mask&~moved,all=mask,large=mask&(d['airy']>=1000))
    if case in groups:
        w['thick'] = np.where(groups[case],d['thick'],w['thick'])
    elif case not in CASES:
        raise ValueError(case)
    if case in ('thermal','all'):
        w['therm'] = np.where(mask,s.t-d['thermal'],w['therm'])
    if case in ('sed','all'):
        w['sed'] = np.where(mask,d['sed'],w['sed'])
    s.dyn = np.where(mask,d['dyn'],w['dyn']) if case in ('dyn','all') else w['dyn']
    if case=='geographic':
        s.dyn = np.where(mask,d['initial_geo'],w['dyn'])
    if case=='movement':
        s.dyn = np.where(mask,w['dyn']+(d['dyn']-d['initial_geo']),w['dyn'])
    z,_,sea = s.surface()
    assert np.isfinite(z).all() and s.p['water_volume_km3']==1.335e9
    water = np.maximum(-z,0.)@s.g.area/1e9
    np.testing.assert_allclose(water,1.335e9,rtol=1.e-6)
    if case=='actual':
        np.testing.assert_array_equal(z,d['current_z'])
        assert sea==d['sea']
    return z,sea,water


def paths(g,d,z,mode):
    start = d['z'] if mode=='raw' else d['marine']
    a = g.area/1e12
    hit = d['hit']>=.5
    moved = d['moved']>=.5
    c = d['current_cont']
    m = d['matched']
    assert not (m & ~c).any()
    initial = m & (start>0) & (start<=200)
    high = z>1000
    new = high & m & (start<=1000)
    lost = initial & (z<=0)
    groups = dict(cont=c, matched=m, exposed=m&hit, moved=m&moved, high=high,
                  high_mixed=high & c & ~m & (d['known']>0),
                  high_unknown=high & c & (d['known']==0), high_ocean=high&~c,
                  high_traced=high&m, grew=new, initial_low=initial, drowned=lost,
                  large=m&(d['airy']>=1000), moderate=m&(d['airy']>=200),
                  stayed=initial&(z>0)&(z<=200),rose=initial&(z>200),
                  final_low=(z>0)&(z<=200),land=z>0)
    for key,b in [('new',new),('lost',lost)]:
        groups.update({key+'_'+k:b&v for k,v in dict(hit=hit,any=d['hit']>0,moved=moved,
                       large=d['airy']>=1000,moderate=d['airy']>=200,
                       both=moved&hit,quiet=~moved&(d['hit']==0)).items()})
    return {k:a[b].sum() for k,b in groups.items()}


def measure(s,d,age,case,idx,ref):
    z,sea,water = solve(s,d,age,case)
    m = reduce_grid(z.astype(np.float32)[idx],4)
    result = dict(sea=sea,water=water,atlas=comparison(ref,m)['1'])
    for mode in MODES:
        y = z if mode=='raw' else marine_surface(z,s.g)[0]
        result[mode] = paths(s.g,d,y,mode)
    return result


def load(s,folder,age,initial_geo):
    with np.load(folder/f'{age}.npz') as f:
        d = dict(f)
    d['initial_geo'] = initial_geo
    d['airy'] = d['deposit']*(1.-s.p['rho_crust']/s.p['rho_mantle'])
    return d


def evaluate(name,ages=AGES):
    folder = OUT/name
    s,_ = restored(controls(name)[0],None,True)
    initial_geo = s.dyn.copy()
    idx = equirect_nodes(s.g,720)
    for age in ages:
        d = load(s,folder,age,initial_geo)
        ref = read_earth(age)
        result = {k:measure(s,d,age,k,idx,ref) for k in CASES}
        (folder/f'{age}.json').write_text(json.dumps(result,allow_nan=False,indent=2))
        a = result['actual']['raw']
        print(name,age,'matched',round(a['matched'],1),'new / exposed %',
              round(a['grew'],1),round(100*a['new_hit']/a['grew'],1),flush=True)


if __name__=='__main__':
    if len(sys.argv)>1:
        evaluate(sys.argv[1],list(map(int,sys.argv[2:])) or AGES)
    else:
        for name in NAMES:
            evaluate(name)
