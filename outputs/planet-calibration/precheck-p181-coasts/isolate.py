"""Retrospectively split the screened exchanges by the plate carrying the high ridge."""
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from masks import START, OUT, CubeSphere, read_earth, reconcile_coasts
from runs import prepare
from extend import run


def split(name):
    g = CubeSphere(217)
    data = dict(np.load(START/'control/initial.npz'))
    c = np.isnan(data['ages'])
    with np.load(OUT/'forward/initial.npz') as f:
        added = ~c & np.isnan(f['ages'])
    target = data['ids'][data['owner']] == 505
    allow = added & (target if name == 'only505' else ~target)
    ages, meta = reconcile_coasts(g,data['ages'],read_earth(250),protect=~allow)
    np.testing.assert_array_equal(allow, ~c & np.isnan(ages))
    assert abs(meta['added_km2']-meta['removed_km2']) < g.area.max()/1e6
    folder = OUT/name
    folder.mkdir()
    np.savez_compressed(folder/'initial.npz',**dict(data,ages=ages))
    (folder/'mask.json').write_text(json.dumps(meta,indent=2))
    print(name,meta,flush=True)
    prepare(name+'-slabs')
    run(name+'-slabs',new_case=True)


if __name__ == '__main__':
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(split,['only505','omit505']))
