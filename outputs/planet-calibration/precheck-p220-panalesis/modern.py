"""Present-day tests and paired release checks at a common spatial scale."""
from audit import OUT, np, table
from planet_reviews.atlas_terrain import grid
from planet_reviews.geography import marine_surface
from scripts.earth_event_atlas import boxes


def measure(maps):
    g = grid(180)
    weights = g.area/1e6
    f = np.arange(g.area.size)
    regions = {'Globe':np.ones(f.size,bool),**boxes(f%360-179.5,89.5-f//360)}
    rows = []
    for mode in ['raw','marine']:
        def read(name):
            z = maps[name].ravel()
            return z if mode=='raw' else marine_surface(z,g)[0]

        ref = read('ETOPO')
        land = ref>0
        low = land & (ref<=200)
        inland = low & land[g.nbr].all(axis=1)
        for name in ['v0_0','PALEOMAP']:
            z = read(name)
            dry = z>0
            for region,mask in regions.items():
                w = weights*mask

                def area(m):
                    return w[m].sum()

                def mean(v,m):
                    return np.average(v[m],weights=w[m])

                rows.append(dict(name=name,region=region,mode=mode,reference_land=area(land),land=area(dry),
                                 land_iou=100*area(dry&land)/area(dry|land),
                                 missed_land=area(land&~dry),extra_land=area(dry&~land),
                                 mae_land=mean(abs(z-ref),land),mae_all=mean(abs(z-ref),mask),
                                 reference_low=area(low),low=area(dry&(z<=200)),
                                 low_flooded=100*area(low&~dry)/area(low),
                                 low_recalled=100*area(low&dry&(z<=200))/area(low),
                                 low_too_high=100*area(low&(z>200))/area(low),
                                 inland_low=area(inland),
                                 inland_recalled=100*area(inland&dry&(z<=200))/area(inland),
                                 low_bias=mean(z-ref,low),low_mae=mean(abs(z-ref),low)))
    table('modern',rows)
    rows = []
    for key,z in maps.items():
        if not key.startswith('v0_'):
            continue
        age = int(key.split('_')[1])
        k = f'v1_{age}'
        if k not in maps:
            continue
        x,y = z.ravel(),maps[k].ravel()
        rows.append(dict(age=age,mae=np.average(abs(x-y),weights=weights),
                         disagree_mkm2=weights[(x>0)!=(y>0)].sum(),
                         land_iou=100*weights[(x>0)&(y>0)].sum()/weights[(x>0)|(y>0)].sum()))
    table('versions',rows)


if __name__ == '__main__':
    with np.load(OUT/'maps.npz') as m:
        measure(dict(m))
