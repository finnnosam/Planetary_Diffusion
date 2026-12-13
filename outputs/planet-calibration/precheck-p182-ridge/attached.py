"""Compare same-plate attachment to two retrospective interventions."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from planet_tectonics.graphops import components
from scripts.earth_relief import reconcile_coasts, sample
from ridge import OUT, START, CubeSphere, build, replay, read_earth
from measure import delivered, footprint


def masks(g,data,ref):
    with np.load(OUT/'age_check.npz') as f:
        added,plate = f['added'],f['plate']
    c = np.isnan(data['ages'])
    z = sample(ref,g.xyz)
    seed = c & (z>0)
    edges = np.where(plate[g.nbr]==plate[:,None],g.nbr,-1)
    labels = components(seed | added,edges)
    attached = added & np.isin(labels,np.unique(labels[seed]))
    assert (labels[seed]>=0).all()
    for k in np.unique(plate[added]):
        print(k,'original dry area / retained additions km²',*(round(g.area[m & (plate==k)].sum()/1e6)
              for m in (seed,attached)))
    cases = {'without926':added & (plate!=926),'pair':added & np.isin(plate,[505,926])}
    rows = delivered('forward',footprint(g)[1])
    direct = rows[(rows[:,2]==505)&(rows[:,3]==2)&(rows[:,5]==926)&(rows[:,6]==2)]
    absent = ~attached[direct[:,4].astype(int)] | ~attached[direct[:,7].astype(int)]
    print('affected direct volume km³',direct[absent,-1].sum(),flush=True)
    if absent.any():
        cases['attached'] = attached
    return cases


def simulate(name):
    g = CubeSphere(217)
    data = dict(np.load(START/'control/initial.npz'))
    folder = OUT/name
    allow = np.load(folder/'allow.npy')
    ages,meta = reconcile_coasts(g,data['ages'],read_earth(250),protect=~allow)
    np.testing.assert_array_equal(np.isfinite(data['ages']) & np.isnan(ages),allow)
    assert abs(meta['added_km2']-meta['removed_km2'])<g.area.max()/1e6
    print(name,meta,flush=True)
    build(folder,data,ages,dict(**meta,method=name))
    replay(name,folder,data)


if __name__ == '__main__':
    data = dict(np.load(START/'control/initial.npz'))
    cases = masks(CubeSphere(217),data,read_earth(250))
    for name,allow in cases.items():
        folder = OUT/name
        folder.mkdir()
        np.save(folder/'allow.npy',allow)
    with ProcessPoolExecutor(3) as pool:
        list(pool.map(simulate,cases))
