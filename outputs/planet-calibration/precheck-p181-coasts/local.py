"""Budget additions and fill ocean ages within the original plate."""
import json
import numpy as np
from planet_tectonics.graphops import nearest_label
from masks import OUT, START, CubeSphere, read_earth, sample, collision_risk


def balanced(g, ages, owner, z, protect):
    edges = np.where(owner[g.nbr] == owner[:,None], g.nbr, -1)
    c = np.isnan(ages)
    candidate = ~c & (z > 0) & ~protect
    idx = np.arange(g.size)
    land, proximity = nearest_label(np.where(c,idx,-1), edges, g.dist)
    candidate &= land >= 0
    donor, distance = nearest_label(np.where(~c & ~candidate,idx,-1), edges, g.dist)
    pool = c & (z <= 0) & (donor >= 0)
    changed = ages.copy()
    for k in np.unique(owner):
        incoming = np.flatnonzero((owner == k) & candidate)
        outgoing = np.flatnonzero((owner == k) & pool)
        incoming = incoming[np.argsort(proximity[incoming],kind='stable')]
        outgoing = outgoing[np.argsort(z[outgoing],kind='stable')]
        limit = g.area[outgoing].sum()
        n = np.searchsorted(np.cumsum(g.area[incoming]),limit,side='right')
        put = incoming[:n]
        budget = g.area[put].sum()
        take = outgoing[:np.argmin(abs(np.r_[0.,np.cumsum(g.area[outgoing])]-budget))]
        assert abs(g.area[take].sum()-budget) <= g.area.max()
        assert (owner[donor[take]] == k).all()
        changed[put] = np.nan
        changed[take] = ages[donor[take]]
    removed = c & ~np.isnan(changed)
    added = ~c & np.isnan(changed)
    meta = dict(added_km2=g.area[added].sum()/1e6, removed_km2=g.area[removed].sum()/1e6,
                discarded_ocean_pct=100*g.area[added].sum()/g.area[~c].sum(),
                mean_fill_km=np.average(distance[removed],weights=g.area[removed])/1000,
                max_fill_km=distance[removed].max()/1000)
    return changed,meta


if __name__ == '__main__':
    data = dict(np.load(START/'control/initial.npz'))
    g = CubeSphere(217)
    z = sample(read_earth(250),g.xyz)
    protect = collision_risk(g,data['owner'],data['velocity'],np.isnan(data['ages']),z)
    ages, meta = balanced(g,data['ages'],data['owner'],z,protect)
    print(meta)
    folder = OUT/'local'
    folder.mkdir()
    np.savez_compressed(folder/'initial.npz',**dict(data,ages=ages))
    (folder/'mask.json').write_text(json.dumps(meta,indent=2))
